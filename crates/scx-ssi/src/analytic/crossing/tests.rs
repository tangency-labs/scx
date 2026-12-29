// Written for solidcorex. Apache-2.0.
//! Two crossing cylinders at every angle: the curves against the section itself, reached from
//! them by Newton steps on the two walls' plain distances.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_curve::Curve;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Cylinder, Surface};

use super::{Pair, Stretch};
use crate::analytic::coaxial::Revolution;
use crate::analytic::{Intersection, IntersectionCurve, Necks, Places, intersect, necks};

/// A cylinder of radius `r` and half length `h` about the unit axis `z` through `o`.
#[derive(Clone, Copy, Debug)]
struct Rod {
    o: Point3,
    z: Vec3,
    r: f64,
    h: f64,
}

impl Rod {
    /// Leaning `lean` from z towards the angle `turn`.
    fn new(o: Point3, lean: f64, turn: f64, r: f64, h: f64) -> Self {
        let (s, c) = fmath::sin_cos(lean);
        let (st, ct) = fmath::sin_cos(turn);
        Self {
            o,
            z: Vec3::new(s * ct, s * st, c),
            r,
            h,
        }
    }

    fn surface(&self) -> (Surface, Extent2d) {
        let side = if self.z.x.abs() < 0.9 {
            Vec3::X
        } else {
            Vec3::Y
        };
        let c = Cylinder::new(
            Frame::new(self.o, self.z, side).unwrap(),
            Length::from_mm(self.r),
            Sense::Forward,
        )
        .unwrap();
        let (lo, hi) = (
            c.from_step(Point2::new(0.0, -self.h)),
            c.from_step(Point2::new(core::f64::consts::TAU, self.h)),
        );
        (
            Surface::Cylinder(c),
            Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap(),
        )
    }

    /// `p`'s signed distance from the wall and the wall's normal there.
    fn off(&self, p: Point3) -> (f64, Vec3) {
        let v = p - self.o;
        let q = v - self.z * v.dot(self.z);
        let rho = q.length();
        (rho - self.r, q / rho)
    }
}

/// How far `p` is from the section of `a` and `b`: least steps to both walls until they end.
fn from_section(a: &Rod, b: &Rod, p: Point3) -> f64 {
    let mut q = p;
    for _ in 0..8 {
        let ((fa, na), (fb, nb)) = (a.off(q), b.off(q));
        // The step in the normals' plane, by their half sum and half difference.
        let (m, l) = ((na + nb) * 0.5, (na - nb) * 0.5);
        let (mm, ll, ml) = (m.dot(m), l.dot(l), m.dot(l));
        let (fm, fl) = ((fa + fb) * 0.5, (fa - fb) * 0.5);
        let det = mm * ll - ml * ml;
        q = q - m * ((fm * ll - fl * ml) / det) - l * ((fl * mm - fm * ml) / det);
    }
    p.distance(q)
}

fn solve(a: &Rod, b: &Rod) -> Closed<Intersection> {
    let ((sa, ea), (sb, eb)) = (a.surface(), b.surface());
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    intersect(&sa, &ea, &sb, &eb, [Accuracy::ZERO; 2], res)
}

fn curves(tag: &str, a: &Rod, b: &Rod) -> Vec<IntersectionCurve> {
    match solve(a, b).as_solved() {
        Some(Intersection::Pieces { curves, points }) => {
            assert!(points.is_empty(), "{tag}: {points:?}");
            curves.clone()
        }
        Some(Intersection::Empty) => Vec::new(),
        other => panic!("{tag}: {other:?}"),
    }
}

fn closed(c: &IntersectionCurve) -> bool {
    let at = |t| c.curve.point(t);
    at(c.span.min()) == at(c.span.max())
}

/// Every curve within its stated distance of the section, along `n_a x n_b`, inside both
/// extents (to twice the tolerance, as the shared clipper keeps a bit between two sides) and
/// ending on a side of one; the stated distance within a sixteenth of the
/// tolerance (and the rounding far out).
fn holds(tag: &str, a: &Rod, b: &Rod, found: &[IntersectionCurve]) {
    // The walls' rounding at `o`, over the least sine they cross at.
    let far = a.o.to_vec().length() + a.h + b.h;
    for c in found {
        assert!(matches!(c.curve, Curve::Nurbs(_)), "{tag}");
        assert!(
            c.near.mm() <= 1e-5 / 16.0 && c.near.mm() > 0.0,
            "{tag}: {:?}",
            c.near
        );
        let (t0, t1) = (c.span.min(), c.span.max());
        for i in 0..=400 {
            let t = t0 + (t1 - t0) * f64::from(i) / 400.0;
            let p = c.curve.point(t);
            let ((_, na), (_, nb)) = (a.off(p), b.off(p));
            let sine = na.cross(nb).length();
            let off = from_section(a, b, p);
            // Each wall by itself, by its own plain distance: no step of this file's between.
            for k in [a, b] {
                let wall = k.off(p).0.abs();
                assert!(
                    wall <= c.near.mm() + 64.0 * f64::EPSILON * far,
                    "{tag} at {t}: {wall:e} off a wall, past {:?}",
                    c.near
                );
            }
            let rounding = 64.0 * f64::EPSILON * far / sine;
            assert!(
                off <= c.near.mm() + rounding,
                "{tag} at {t}: {off:e} past {:?}",
                c.near
            );
            let (q0, q1) = (
                c.curve.point((t - 1e-4).max(t0)),
                c.curve.point((t + 1e-4).min(t1)),
            );
            assert!(
                na.cross(nb).dot(q1 - q0) > 0.0,
                "{tag} at {t}: runs backwards"
            );
            for k in [a, b] {
                let past = (p - k.o).dot(k.z).abs() - k.h;
                assert!(past <= 2e-5, "{tag} at {t}: outside by {past:e}");
            }
        }
        if !closed(c) {
            for t in [t0, t1] {
                let p = c.curve.point(t);
                let on = [a, b].map(|k| ((p - k.o).dot(k.z).abs() - k.h).abs());
                assert!(on[0].min(on[1]) <= 1e-11, "{tag}: an end inside, {on:?}");
            }
        }
    }
}

/// Rods of 3 and `3 + dr` crossing at their middles: past the neck `2 sqrt(6 dr / s)` the
/// section is two branches, each cut by the rods' ends or a whole loop; under it, the equal
/// pair's four arcs between two nodes.
#[test]
fn rods_of_nearly_one_radius_on_nearly_one_axis() {
    for x in [0.0, 2000.0] {
        let o = Point3::new(x, 0.0, 0.0);
        for lean in [1.5, 0.1, 4.5e-3, 4.5e-4, 4.5e-5, 1e-5] {
            for dr in [1e-9, 1e-7, 1e-5, 1.99e-5] {
                let a = Rod::new(o, lean, 0.0, 3.0, 10.0);
                let b = Rod::new(o, lean, core::f64::consts::FRAC_PI_4, 3.0 + dr, 10.0);
                let tag = format!("x {x} lean {lean} dr {dr}");
                let s = a.z.cross(b.z).length();
                assert!(2.0 * (6.0 * dr / s).sqrt() > 1e-5, "{tag}: a node");
                // `z = (y' - c y) / s` is greatest at `y = -r_a`, least at `y = r_a`.
                let gap = dr * (6.0 + dr);
                let top = ((9.0 + gap).sqrt() + 3.0 * (1.0 - s * s).sqrt()) / s;
                let low = ((9.0 + gap).sqrt() - 3.0 * (1.0 - s * s).sqrt()) / s;
                for (p, q) in [(a, b), (b, a)] {
                    let found = curves(&tag, &p, &q);
                    holds(&tag, &p, &q, &found);
                    let want = if top < 9.0 {
                        [2, 2]
                    } else if low > 11.0 {
                        [0, 0]
                    } else {
                        // Each loop crosses the ends' heights twice.
                        [2, 0]
                    };
                    let got = [found.len(), found.iter().filter(|c| closed(c)).count()];
                    if !(9.0..=11.0).contains(&top) && !(9.0..=11.0).contains(&low) {
                        assert_eq!(got, want, "{tag}: top {top} low {low}");
                    }
                }
            }
        }
    }
}

/// Axes that pass each other by a hair: one loop where neither rod holds the other's section,
/// two where one does, however long the rods are.
#[test]
fn rods_whose_axes_pass_each_other() {
    for h in [1e2, 1e4] {
        for lean in [1.5, 0.7, 0.1, 1e-2] {
            for (r, d, loops) in [
                (3.0, 1e-5, 1),
                (3.0, 1.99e-5, 1),
                (3.0 + 1e-6, 1e-5, 1),
                (3.0 + 4e-6, 1e-6, 2),
                (3.0 + 1e-5, 1e-6, 2),
            ] {
                let a = Rod::new(Point3::new(2.0, 5.0, -1.0), 0.3, 0.8, 3.0, h);
                // `b` leans in the plane of `a`'s axis and z, moved square to it.
                let n = Vec3::new(-fmath::sin(0.8), fmath::cos(0.8), 0.0);
                let b = Rod {
                    o: a.o + n * d,
                    r,
                    ..Rod::new(a.o, 0.3 + lean, 0.8, r, h)
                };
                let tag = format!("h {h} lean {lean} r {r} d {d}");
                for (p, q) in [(a, b), (b, a)] {
                    let found = curves(&tag, &p, &q);
                    holds(&tag, &p, &q, &found);
                    // At a lean of 0.01 the short rods end before the loop does.
                    if h > 1e3 || lean > 0.05 {
                        assert_eq!(found.len(), loops, "{tag}");
                        assert!(found.iter().all(closed), "{tag}");
                    }
                }
            }
        }
    }
}

/// One rod inside the other and touching it at one side (`d = r_b - r_a`): not this module's, whose
/// proof has no rate at a node. Answered as the equal pair, with its two nodes.
#[test]
fn nearly_equal_rods_touching_at_one_side_are_the_equal_pair() {
    for lean in [1.5, 0.1, 1e-2] {
        for d in [1e-9, 1e-7, 1e-6] {
            let a = Rod::new(Point3::ORIGIN, 0.0, 0.0, 3.0, 1e3);
            let b = Rod {
                o: Point3::new(0.0, d, 0.0),
                r: 3.0 + d,
                ..Rod::new(Point3::ORIGIN, lean, 0.0, 3.0, 1e3)
            };
            for (p, q) in [(a, b), (b, a)] {
                let answer = solve(&p, &q);
                let Some(Intersection::Pieces { curves, points }) = answer.as_solved() else {
                    panic!("lean {lean} d {d}: {answer:?}")
                };
                assert_eq!(points.len(), 2, "lean {lean} d {d}");
                assert!(
                    curves.iter().all(|c| matches!(c.curve, Curve::Ellipse(_))),
                    "lean {lean} d {d}"
                );
            }
        }
    }
}

/// Beyond two tolerances the crossing solver declines. The nodal
/// solver runs first, so only off the tangent tee must tracing follow.
#[test]
fn rods_apart_by_more_than_two_tolerances_are_left_to_the_trace_off_the_tee() {
    for (dr, d) in [(2.01e-5, 0.0), (0.0, 2.01e-5), (1.5e-5, 1.4e-5), (0.5, 0.0)] {
        let a = Rod::new(Point3::ORIGIN, 0.0, 0.0, 3.0, 10.0);
        let b = Rod {
            o: Point3::new(0.0, d, 0.0),
            r: 3.0 + dr,
            ..Rod::new(Point3::ORIGIN, 0.7, 0.0, 3.0, 10.0)
        };
        assert!(solve(&a, &b).is_general(), "dr {dr} d {d}");
    }
}

/// The two sides of the node: rods whose branches pass within the tolerance cross, and say
/// how far their curves may stand off; ones that pass farther apart do not.
#[test]
fn branches_cross_only_where_they_pass_within_the_tolerance() {
    let lean = 0.1;
    let turn = core::f64::consts::FRAC_PI_2;
    let a = Rod::new(Point3::ORIGIN, lean, 0.0, 3.0, 10.0);
    let s =
        a.z.cross(Rod::new(Point3::ORIGIN, lean, turn, 3.0, 10.0).z)
            .length();
    // The neck is `2 sqrt((r_b^2 - r_a^2) / s)`.
    let dr = |neck: f64| neck * neck * s / 4.0 / 6.0;
    for (neck, nodes) in [(0.9e-5, 2), (1.1e-5, 0), (1e-3, 0)] {
        let b = Rod::new(Point3::ORIGIN, lean, turn, 3.0 + dr(neck), 10.0);
        let answer = solve(&a, &b);
        let Some(Intersection::Pieces { curves, points }) = answer.as_solved() else {
            panic!("neck {neck}: {answer:?}")
        };
        assert_eq!(points.len(), nodes, "neck {neck}");
        for c in curves {
            let limit = if nodes > 0 {
                0.5 * neck * 1.001
            } else {
                1e-5 / 16.0
            };
            assert!(c.near.mm() <= limit, "neck {neck}: {:?}", c.near);
        }
    }
}

/// A side of an extent through a joint of the curve's cubics (a square tee cut along the plane of
/// its axes, and through the points half a quarter turn on), or a rounding off it: no curve
/// ends in a cubic too short to have a tangent.
#[test]
fn a_side_through_a_joint_leaves_no_stub() {
    let branch = Rod::new(Point3::ORIGIN, core::f64::consts::FRAC_PI_2, 0.0, 3.0, 10.0);
    for height in [0.0, 3.0 * fmath::sin(core::f64::consts::FRAC_PI_4)] {
        for off in [
            0.0, 2e-16, -2e-16, 1e-15, -1e-15, 1e-13, -1e-13, 1e-9, -1e-9,
        ] {
            let o = Point3::new(0.0, 0.0, height + off + 10.0);
            let pipe = Rod::new(o, 0.0, 0.0, 3.0 + 1e-5, 10.0);
            let tag = format!("height {height} off {off:e}");
            let found = curves(&tag, &pipe, &branch);
            holds(&tag, &pipe, &branch, &found);
            assert_eq!(found.len(), 2, "{tag}");
            for c in &found {
                let Curve::Nurbs(n) = &c.curve else {
                    panic!("{tag}")
                };
                let p = n.points();
                let k = p.len();
                for [a, b] in [[p[0], p[1]], [p[k - 2], p[k - 1]]] {
                    let gap = Point3::from_array(a).distance(Point3::from_array(b));
                    assert!(gap > 1e-4, "{tag}: an end cubic {gap:e} long");
                }
            }
        }
    }
}

/// Axes a hair off square, either way: the cosine, `1e-8`, is not lost beside the sine. Taken from the
/// sine it was zero, and the curves of rods of 2000 stood 2e-5 off the second wall and said 6.25e-7.
#[test]
fn rods_a_hair_off_square_keep_their_lean() {
    for r in [100.0, 2000.0] {
        for (tilt, way) in [(1e-8, 1.0), (-1e-8, 1.0), (1e-8, -1.0), (-1e-8, -1.0)] {
            let rod = |z, r| Rod {
                o: Point3::ORIGIN,
                z,
                r,
                h: 2.0 * r,
            };
            let a = rod(Vec3::Z, r);
            let b = rod(Vec3::new(1.0, 0.0, tilt) * way, r + 1e-5);
            let tag = format!("r {r} tilt {tilt:e} way {way}");
            for (p, q) in [(a, b), (b, a)] {
                let found = curves(&tag, &p, &q);
                holds(&tag, &p, &q, &found);
                assert_eq!(found.len(), 2, "{tag}");
                assert!(found.iter().all(closed), "{tag}");
            }
        }
    }
}

/// The part of the section dropped as outside the extents is, by the walls' own equations: on rods
/// of 2000 tilted `1e-8` off square the points at `|Y| = r / 2` stand at `sqrt((1 + tilt^2) (r_b^2 -
/// Y^2)) +- 1.7e-5`, and an end between the two keeps half of them.
#[test]
fn a_part_is_dropped_only_past_the_end() {
    let (r, big, tilt) = (2000.0, 2000.0 + 1e-5, 1e-8);
    let (across, along) = (0.5 * r, r * 0.75_f64.sqrt());
    let mid = ((1.0 + tilt * tilt) * (big * big - across * across)).sqrt();
    let whole = |rod: &Rod| {
        let (s, e) = rod.surface();
        Revolution::of(&s, &e).unwrap()
    };
    for tilt in [tilt, -tilt] {
        for past in [1e-7, -1e-7] {
            let a = Rod {
                o: Point3::ORIGIN,
                z: Vec3::Z,
                r,
                h: mid - tilt.abs() * along + past,
            };
            let b = Rod {
                o: Point3::ORIGIN,
                z: Vec3::new(1.0, 0.0, tilt),
                r: big,
                h: 2.0 * r,
            };
            let pair = Pair::of(&whole(&a), &whole(&b), 1e-5).unwrap();
            let turn = core::f64::consts::FRAC_PI_3;
            let dropped = [1.0, 2.0, 4.0, 5.0]
                .iter()
                .flat_map(|k| [1.0, -1.0].map(|sign| (k * turn, sign)))
                .filter(|&(t, sign)| {
                    let on = Stretch {
                        on_a: true,
                        sign,
                        t: [t, t],
                    };
                    pair.outside(&on, t, t)
                })
                .count();
            let want = if past > 0.0 { 4 } else { 8 };
            assert_eq!(dropped, want, "tilt {tilt:e} past {past:e}");
        }
    }
}

/// Radii that differ by less than a point's rounding far out are not equal: the branches pass
/// `2 sqrt((r_b^2 - r_a^2) / s)` apart, 2.3e-4 for `1e-12` at a sine of `4.5e-4`, and the section is
/// two branches at `x = 2000` as at `x = 0`.
#[test]
fn a_radius_apart_by_a_rounding_is_no_node_where_the_branches_part() {
    for x in [0.0, 2000.0] {
        let o = Point3::new(x, 0.0, 0.0);
        for lean in [4.5e-4, -4.5e-4] {
            for dr in [1e-12, 4e-14] {
                let a = Rod::new(o, 0.0, 0.0, 3.0, 10.0);
                let b = Rod::new(o, lean, 0.0, 3.0 + dr, 10.0);
                let tag = format!("x {x} lean {lean} dr {dr:e}");
                for (p, q) in [(a, b), (b, a)] {
                    let found = curves(&tag, &p, &q);
                    holds(&tag, &p, &q, &found);
                    assert_eq!(found.len(), 2, "{tag}");
                }
            }
        }
    }
}

/// A node's curves state at least how far they stand from the section. From the node to the nearest
/// branch is `sqrt((r_b^2 - r_a^2) / s)`: `4.9e-7` for radii `4e-14` apart on square axes, not
/// nothing. Equal radii on axes that meet cross in the ellipses themselves.
#[test]
fn a_node_states_how_far_its_curves_stand_from_the_branches() {
    for x in [0.0, 2000.0] {
        let o = Point3::new(x, 0.0, 0.0);
        for lean in [core::f64::consts::FRAC_PI_2, 0.3] {
            for dr in [0.0, 4e-14, 1e-13, 1e-12] {
                let a = Rod::new(o, 0.0, 0.0, 3.0, 20.0);
                let b = Rod::new(o, lean, 0.0, 3.0 + dr, 20.0);
                let s = a.z.cross(b.z).length();
                let least = ((b.r - a.r) * (b.r + a.r) / s).sqrt();
                let tag = format!("x {x} lean {lean} dr {dr:e}");
                for (p, q) in [(a, b), (b, a)] {
                    let answer = solve(&p, &q);
                    let Some(Intersection::Pieces { curves, points }) = answer.as_solved() else {
                        panic!("{tag}: {answer:?}")
                    };
                    assert_eq!(points.len(), 2, "{tag}");
                    for c in curves {
                        let near = c.near.mm();
                        assert!(near >= least, "{tag}: {near:e} under {least:e}");
                        assert!(near <= 1.001 * least + 1e-9, "{tag}: {near:e}");
                    }
                }
            }
        }
    }
}

/// A node's curves are the section's own ellipses however near one of them is to a circle or to
/// two lines, which a plane's section by itself is read as (`section::cylinder`): each stands
/// within what it states of both walls and of the section all along, not only by the node. The circle
/// stood 3.2e-8 off its own wall at 0.016 rad, where radii `1e-16` apart state 3.5e-9 and equal ones
/// nothing; the lines 1.8e-7 off the other wall at 1.9e-5 rad.
#[test]
fn a_nodes_curves_are_the_sections_own_ellipses() {
    // Radius, half length, lean: the first is nearly square to one plane, the last two nearly along the
    // other.
    for (r, h, lean) in [
        (0.001, 1.0, 0.016),
        (0.01, 1.0, 1e-3),
        (0.001, 1.0, 1.9e-5),
        (3.0, 1.0, 1.9e-5),
    ] {
        for way in [lean, -lean] {
            for dr in [0.0, 1e-16] {
                let a = Rod::new(Point3::ORIGIN, 0.0, 0.0, r, h);
                let b = Rod::new(Point3::ORIGIN, way, 0.0, r + dr, h);
                let tag = format!("r {r} lean {way} dr {dr:e}");
                for (p, q) in [(a, b), (b, a)] {
                    let answer = solve(&p, &q);
                    let Some(Intersection::Pieces { curves, points }) = answer.as_solved() else {
                        panic!("{tag}: {answer:?}")
                    };
                    // The long ellipse is cut by the ends into two strands, or ends inside them.
                    let long = r / fmath::sin(0.5 * lean) > h;
                    let pieces = if long { 6 } else { 4 };
                    assert_eq!((curves.len(), points.len()), (pieces, 2), "{tag}");
                    assert_eq!(curves.iter().all(|c| c.near > Length::ZERO), b.r > a.r);
                    assert_eq!(curves.iter().all(|c| c.on_surfaces.is_some()), b.r > a.r);
                    for c in curves {
                        let (t0, t1) = (c.span.min(), c.span.max());
                        for i in 0..=400 {
                            let t = t0 + (t1 - t0) * f64::from(i) / 400.0;
                            let x = c.curve.point(t);
                            let ((fa, na), (fb, nb)) = (p.off(x), q.off(x));
                            let rounding = 64.0 * f64::EPSILON * (p.h + q.h);
                            let wall = fa.abs().max(fb.abs());
                            assert!(
                                wall <= c.near.mm() + rounding,
                                "{tag} at {t}: {wall:e} off a wall, past {:?}",
                                c.near
                            );
                            let on = c.on_surfaces.unwrap_or(Length::ZERO);
                            assert!(on <= c.near, "{tag}: {on:?} past {:?}", c.near);
                            assert!(
                                wall <= on.mm() + rounding,
                                "{tag} at {t}: {wall:e} off a wall, past {on:?}"
                            );
                            // By the node the walls are all but tangent and the steps to the
                            // section are not to be read.
                            let sine = na.cross(nb).length();
                            if sine > 0.1 * lean {
                                let off = from_section(&p, &q, x);
                                assert!(
                                    off <= c.near.mm() + rounding / sine,
                                    "{tag} at {t}: {off:e} off the section, past {:?}",
                                    c.near
                                );
                            }
                        }
                        assert!(matches!(c.curve, Curve::Ellipse(_)), "{tag}: {:?}", c.curve);
                    }
                }
            }
        }
    }
}

/// Two rounds of 15 on axes that a rounding parts: the branches pass 4.6e-6 apart (9e-6 at `3e-13`), so
/// the ellipses state 2.3e-6 of the section, and are on both walls to a rounding all the same, which
/// they state too.
#[test]
fn a_nodes_curves_say_how_far_they_stand_off_the_walls() {
    for (d, most) in [(8e-14, 1e-11), (3e-13, 1e-11)] {
        let a = Rod::new(Point3::ORIGIN, 0.0, 0.0, 15.0, 20.0);
        let b = Rod::new(Point3::new(0.0, d, 0.0), 0.463_647_609, 0.0, 15.0, 20.0);
        for (p, q) in [(a, b), (b, a)] {
            let answer = solve(&p, &q);
            let Some(Intersection::Pieces { curves, .. }) = answer.as_solved() else {
                panic!("{d:e}: {answer:?}")
            };
            assert!(!curves.is_empty());
            for c in curves {
                assert!(matches!(c.curve, Curve::Ellipse(_)), "{d:e}: {:?}", c.curve);
                assert!(
                    c.near.mm() >= (30.0 * d / 0.447_3).sqrt(),
                    "{d:e}: {:?}",
                    c.near
                );
                let on = c.on_surfaces.unwrap().mm();
                // `d` off one wall or the other, or half of it off each.
                assert!(on >= 0.5 * d && on <= most, "{d:e}: {on:e}");
                let rounding = 64.0 * f64::EPSILON * (p.h + q.h);
                let (t0, t1) = (c.span.min(), c.span.max());
                for i in 0..=400 {
                    let x = c.curve.point(t0 + (t1 - t0) * f64::from(i) / 400.0);
                    let off = p.off(x).0.abs().max(q.off(x).0.abs());
                    assert!(
                        off <= on + rounding,
                        "{d:e}: {off:e} off a wall, past {on:e}"
                    );
                }
            }
        }
    }
}

/// With equal displacement and radius difference the same limit
/// still excludes Pair, but the near tee has a bounded closed form.
#[test]
fn the_near_tee_outside_the_crossing_limit_has_both_lobes() {
    let a = Rod::new(Point3::ORIGIN, 0.0, 0.0, 3.0, 10.0);
    let b = Rod {
        o: Point3::new(0.0, 1.5e-5, 0.0),
        r: 3.0 + 1.5e-5,
        ..Rod::new(Point3::ORIGIN, 0.7, 0.0, 3.0, 10.0)
    };
    let whole = |rod: &Rod| {
        let (s, e) = rod.surface();
        Revolution::of(&s, &e).unwrap()
    };
    for (x, y) in [(&a, &b), (&b, &a)] {
        assert!(Pair::of(&whole(x), &whole(y), 1e-5).is_none());
        let answer = solve(x, y);
        let Some(Intersection::Pieces { curves, points }) = answer.as_solved() else {
            panic!("{answer:?}")
        };
        assert_eq!(curves.len(), 2);
        assert_eq!(points.len(), 1);
        for c in curves {
            assert!(matches!(c.curve, Curve::Nurbs(_)));
            let bound = c.near.mm();
            assert!(bound > 0.0 && bound <= 1e-5);
            for i in 0..=1024 {
                let t = c.span.min() + (c.span.max() - c.span.min()) * f64::from(i) / 1024.;
                let p = c.curve.point(t);
                assert!(a.off(p).0.abs() <= bound && b.off(p).0.abs() <= bound);
            }
        }
    }
}

/// Two bars of 5000, their axes square and `1e-6` apart (issue #804): the branches pass each other
/// 0.2 mm apart at both necks, so the section is one loop however large the bars are.
#[test]
fn large_rods_a_hair_apart_have_one_loop() {
    for (r, d) in [(5000.0, 1e-6), (5000.0, 1.9e-5), (50_000.0, 1e-6)] {
        let tag = format!("r {r} d {d:e}");
        let a = Rod::new(Point3::ORIGIN, 0.0, 0.0, r, 3.0 * r);
        let b = Rod::new(
            Point3::new(0.0, d, 0.0),
            core::f64::consts::FRAC_PI_2,
            0.0,
            r,
            3.0 * r,
        );
        let found = curves(&tag, &a, &b);
        assert_eq!(found.len(), 1, "{tag}");
        assert!(closed(&found[0]), "{tag}");
        holds(&tag, &a, &b, &found);
    }
}

/// Which section two bars square to each other are given, by the radii's difference and the axes' distance, and that
/// [`necks`] says the same: a caller reads a seam against it before it has it. Bars that touch at one neck are the tee,
/// one node, where the rounding of the touch is small beside the radii's difference (0.05 by 1e-6, 5 by 4e-6); two
/// ellipses, two nodes, where it is not and one sphere fits both walls to the resolution (5 by 1e-6); and neither where the
/// touch is off by 1e-12 and no sphere fits (5 by 8e-6), which is traced.
#[test]
fn the_necks_of_two_bars_are_as_their_section_is_given() {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let quarter = core::f64::consts::FRAC_PI_2;
    for (r, wider, d, want, points) in [
        (0.05, 1e-6, 1e-6, Some(Necks::One), Some(1)),
        (5.0, 4e-6, 4e-6, Some(Necks::One), Some(1)),
        (5.0, 1e-6, 1e-6, Some(Necks::Nodes), Some(2)),
        (5.0, 8e-6, 8e-6 + 1e-12, Some(Necks::One), None),
        (5.0, 0.0, 0.0, Some(Necks::Nodes), Some(2)),
        (5.0, 0.0, 1e-6, Some(Necks::Branches), Some(0)),
        (5.0, 2e-5, 1e-5, None, None),
    ] {
        let a = Rod::new(Point3::ORIGIN, 0.0, 0.0, r, 3.0 * r);
        let b = Rod::new(Point3::new(0.0, d, 0.0), quarter, 0.0, r + wider, 3.0 * r);
        for (x, y) in [(&a, &b), (&b, &a)] {
            let ((sx, ex), (sy, ey)) = (x.surface(), y.surface());
            let acc = [Accuracy::ZERO; 2];
            let paid = || Ok::<(), ()>(());
            let got = necks(&sx, &ex, &sy, &ey, acc, res, Places::AsStored, paid);
            assert_eq!(got, Ok(want), "{r} {wider:e} {d:e}");
            let given = match solve(x, y).as_solved() {
                Some(Intersection::Pieces { points, .. }) => Some(points.len()),
                _ => None,
            };
            assert_eq!(given, points, "{r} {wider:e} {d:e}");
        }
    }
}

/// Two short bars, of 2e-4 and 2.04e-4 with their axes 4e-6 less 1e-10 apart, 0.02 rad to each other: one sphere
/// fits both walls to the resolution, but over a first wall 4e-4 long the plane of one ellipse has no direction that
/// can be told, and so no ellipse is given: the two are parallel there to the resolution, and [`necks`] says that in
/// either order. With both bars long the ellipses are given, and it says two nodes. The section it solves to know
/// that is paid for before, once.
#[test]
fn two_nodes_are_said_only_of_a_section_given_so() {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let bars = |h: f64| {
        let o = Point3::new(0.0, 4e-6 - 1e-10, 0.0);
        let a = Rod::new(Point3::ORIGIN, 0.0, 0.0, 2e-4, h);
        (a, Rod::new(o, 0.02, 0.0, 2.04e-4, 0.01))
    };
    for (h, want, points, asked) in [
        (2e-4, Necks::Along, None, 0),
        (0.01, Necks::Nodes, Some(2), 1),
    ] {
        let (a, b) = bars(h);
        for (x, y) in [(&a, &b), (&b, &a)] {
            let ((sx, ex), (sy, ey)) = (x.surface(), y.surface());
            let ask = |pay: &mut dyn FnMut() -> Result<(), ()>| {
                let acc = [Accuracy::ZERO; 2];
                necks(&sx, &ex, &sy, &ey, acc, res, Places::AsStored, pay)
            };
            let mut paid = 0;
            let got = ask(&mut || {
                paid += 1;
                Ok(())
            });
            assert_eq!((got, paid), (Ok(Some(want)), asked), "{h:e}");
            if asked > 0 {
                assert_eq!(ask(&mut || Err(())), Err(()), "{h:e}");
            }
            let given = match solve(x, y) {
                Closed::Solved(Intersection::Pieces { points, .. }) => Some(points.len()),
                _ => None,
            };
            assert_eq!(given, points, "{h:e}");
        }
    }
}
