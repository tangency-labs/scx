// Written for solidcorex. Apache-2.0.
//! The field path (73 §4.5, row SM6a): an analytic side's implicit form over the other
//! side's Bernstein net, traced in that side's uv.
//!
//! - the field's coefficients are within their bound of the exact rational computation
//!   (`scx_testkit::rat`), for every kind's form over plane and cylinder nets;
//! - the traced branches of SM0 truths (`scx_testkit::ssi_truth`) lie on both surfaces
//!   within their certificates, and every truth sample lies near a traced chord;
//! - a coincident patch (all-zero field) is told apart from a coplanar neighbour beside it
//!   and from a parallel plane just beyond the coincidence, and agrees with the closed forms;
//! - the answer is the same bits every run, and any budget that suffices gives it.

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use core::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

use scx_algo::bernstein::{Bernstein2, Bounded};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net as PointNet, NurbsSurface, ParamAxis};
use scx_surface::{Closed, Cone, Cylinder, Plane, Sphere, Surface, Torus};
use scx_testkit::rat::Rat;
use scx_testkit::ssi_truth::{
    Surf, Truth, cylinders_parallel, cylinders_perpendicular, sphere_sphere, tiny_loop,
    torus_plane_parallel, viviani,
};

use super::{nurbs_sphere_and_plane, tpipe};
use crate::SsiError;
use crate::analytic::{self, Intersection, Overlap};
use crate::general::implicit::Implicit;
use crate::general::net::Net;
use crate::general::pieces::{CellStore, kept_onto_knots, onto_knots};
use crate::general::{NodeKind, OnSurface, SharedRegion, Traced, intersect, intersect_sampled};

/// The accuracy the traces run at: coarse, so a debug run stays quick.
const ACC: f64 = 1e-6;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn acc() -> [Accuracy; 2] {
    let a = Accuracy::new(mm(ACC)).unwrap();
    [a, a]
}

fn res() -> Resolution {
    Resolution::new(mm(1e-9)).unwrap()
}

/// The coincidence of `acc()` at `res()`: the bound the traces are asked for.
fn zone() -> Length {
    scx_num::units::coincident(res(), acc()[0], acc()[1])
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let [ox, oy, oz] = o;
    let [zx, zy, zz] = z;
    let [xx, xy, xz] = x;
    Frame::new(
        Point3::new(ox, oy, oz),
        Vec3::new(zx, zy, zz),
        Vec3::new(xx, xy, xz),
    )
    .unwrap()
}

/// A frame turned off every axis: `z` along `(1, 2, 2) / 3`, `x` along `(2, 1, -2) / 3`.
fn tilted(o: [f64; 3]) -> Frame {
    let t = 1.0 / 3.0;
    frame(o, [t, 2.0 * t, 2.0 * t], [2.0 * t, t, -2.0 * t])
}

fn rect(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

fn nurbs(s: &Surface, e: Extent2d) -> (Surface, Extent2d) {
    (Surface::Nurbs(Arc::new(s.to_nurbs(&e).unwrap())), e)
}

fn trace(pair: &[(Surface, Extent2d); 2], budget: &mut Budget) -> Result<Traced, SsiError> {
    let [(a, ae), (b, be)] = pair;
    intersect(a, ae, b, be, acc(), res(), zone(), budget, &Stop::new())
}

fn p3(p: [f64; 3]) -> Point3 {
    let [x, y, z] = p;
    Point3::new(x, y, z)
}

fn dist(a: Point3, b: Point3) -> f64 {
    (a - b).length()
}

fn point_segment(p: Point3, a: Point3, b: Point3) -> f64 {
    let ab = b - a;
    let l2 = ab.dot(ab);
    let t = if l2 > 0.0 {
        ((p - a).dot(ab) / l2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    dist(p, a + ab * t)
}

// --- the Bernstein field against exact rationals ----------------------------------------

fn rat(x: f64) -> Rat {
    Rat::from_f64(x).unwrap()
}

/// `sum c_i B_i(t)` exactly (de Casteljau in rationals).
fn casteljau(c: &[Rat], t: &Rat) -> Rat {
    let one_minus = &Rat::one() - t;
    let mut c = c.to_vec();
    for k in (1..c.len()).rev() {
        for i in 0..k {
            c[i] = &(&c[i] * &one_minus) + &(&c[i + 1] * t);
        }
    }
    c.swap_remove(0)
}

/// A tensor polynomial's value at `(s, t)`, exactly: its coefficients `c[i (dv + 1) + j]`
/// read as exact rationals.
fn exact_value(f: &Bernstein2, s: &Rat, t: &Rat) -> Rat {
    let (_, dv) = f.degrees();
    let rows: Vec<Rat> = f
        .coefficients()
        .chunks(dv + 1)
        .map(|row| casteljau(&row.iter().map(|&x| rat(x)).collect::<Vec<_>>(), t))
        .collect();
    casteljau(&rows, s)
}

/// The kinds' shapes, as the reference reads them.
#[derive(Clone, Copy)]
enum Shape {
    Plane,
    Cylinder(f64),
    Cone(f64, f64),
    Sphere(f64),
    Torus(f64, f64),
}

/// `W^k f0(M (H - O W) / W)` at `(s, t)` over `net`, in exact rationals from the stored
/// doubles: the frame's axes (z times the sense), its origin and the shape's constants.
fn exact_field(net: &Net, f: &Frame, sign: f64, shape: Shape, s: &Rat, t: &Rat) -> Rat {
    let w = exact_value(&net.w, s, t);
    let o = f.origin();
    let d: Vec<Rat> = net
        .h
        .iter()
        .zip([o.x, o.y, o.z])
        .map(|(h, o)| &exact_value(h, s, t) - &(&rat(o) * &w))
        .collect();
    let (x, y, z) = (*f.x(), *f.y(), *f.z() * sign);
    let local = |m: Vec3| &(&(&rat(m.x) * &d[0]) + &(&rat(m.y) * &d[1])) + &(&rat(m.z) * &d[2]);
    let (lx, ly, lz) = (local(x), local(y), local(z));
    let sq = |a: &Rat| a * a;
    let radial = &sq(&lx) + &sq(&ly);
    let w2 = sq(&w);
    match shape {
        Shape::Plane => lz,
        Shape::Cylinder(r) => &radial - &(&sq(&rat(r)) * &w2),
        Shape::Cone(r, k) => &radial - &sq(&(&(&rat(r) * &w) + &(&rat(k) * &lz))),
        Shape::Sphere(r) => &(&radial + &sq(&lz)) - &(&sq(&rat(r)) * &w2),
        Shape::Torus(big, small) => {
            let c = &sq(&rat(big)) - &sq(&rat(small));
            let s = &(&radial + &sq(&lz)) + &(&c * &w2);
            let four = &rat(4.0) * &sq(&rat(big));
            &sq(&s) - &(&(&four * &radial) * &w2)
        }
    }
}

/// Every kind's form, in a tilted frame and both senses (with the frame and sign the exact
/// field takes), and a tilted plane's net and a cylinder's quarter-arc net.
#[allow(clippy::type_complexity)]
fn forms_and_nets() -> (Vec<(Surface, Frame, f64, Shape)>, [(Surface, Extent2d); 2]) {
    let o = [0.25, -0.5, 0.75];
    let mut forms = Vec::new();
    for sense in [Sense::Forward, Sense::Reversed] {
        let sign = sense.sign();
        let f = tilted(o);
        forms.push((Surface::Plane(Plane::new(f)), f, 1.0, Shape::Plane));
        let c = Cylinder::new(f, mm(1.25), sense).unwrap();
        forms.push((Surface::Cylinder(c), f, sign, Shape::Cylinder(1.25)));
        let k = Cone::new(f, mm(0.75), 0.3, sense).unwrap();
        let slope = fmath::tan(0.3);
        forms.push((Surface::Cone(k), f, sign, Shape::Cone(0.75, slope)));
        let s = Sphere::new(f, mm(2.5), sense).unwrap();
        forms.push((Surface::Sphere(s), f, sign, Shape::Sphere(2.5)));
        let t = Torus::new(f, mm(3.0), mm(1.25), sense).unwrap();
        forms.push((Surface::Torus(t), f, sign, Shape::Torus(3.0, 1.25)));
    }
    let nets = [
        (
            Surface::Plane(Plane::new(frame(
                [0.5, 0.25, -1.0],
                [0.6, 0.0, 0.8],
                [0.0, 1.0, 0.0],
            ))),
            rect(-1.0, 0.5, 2.0, 3.0),
        ),
        (
            Surface::Cylinder(
                Cylinder::new(
                    frame([1.0, 0.0, 0.5], [0.0, 0.6, 0.8], [1.0, 0.0, 0.0]),
                    mm(2.0),
                    Sense::Forward,
                )
                .unwrap(),
            ),
            rect(0.25, -1.0, 2.0 * FRAC_PI_2 - 0.5, 2.0),
        ),
    ];
    (forms, nets)
}

/// Checks `make`'s field of each form over each net (`forms_and_nets`) against the exact
/// one at 25 dyadic `(s, t)`: within its bound, the bound no more than `rel` of its size.
fn within_the_exact_rationals(make: impl Fn(&Implicit, &Net) -> Bounded, rel: f64) {
    let (forms, nets) = forms_and_nets();
    let ts = [0.0, 0.25, 0.375, 0.8125, 1.0];
    for (ns, ne) in &nets {
        let net = Net::of(ns, ne).unwrap();
        for (fs, f, sign, shape) in &forms {
            let form = Implicit::of(fs).unwrap();
            let g = make(&form, &net);
            let size = g.f.max_abs_coefficient();
            assert!(g.err <= rel * size.max(1.0), "{} {size}", g.err);
            let bound = rat(g.err);
            for s in ts {
                for t in ts {
                    let (sr, tr) = (rat(s), rat(t));
                    let want = exact_field(&net, f, *sign, *shape, &sr, &tr);
                    let got = exact_value(&g.f, &sr, &tr);
                    let off = (&got - &want).abs();
                    assert!(off <= bound, "{} > {} at {s} {t}", off.to_f64(), g.err);
                }
            }
        }
    }
}

/// Every kind's form over each net: the computed field is within its bound of the exact
/// one, and the bound is not vacuous.
#[test]
fn the_field_is_within_its_bound_of_the_exact_rationals() {
    within_the_exact_rationals(|form, net| form.field(net).unwrap(), 1e-12);
}

/// The field made about a point (row PF2043, [`Implicit::field_about`]) is the same exact
/// polynomial: within its bound of the exact field, about the net's middle and about a
/// point off it and off the form's surface.
#[test]
fn the_field_about_a_point_is_within_its_bound_of_the_exact_rationals() {
    for off in [[0.0; 3], [0.375, -1.25, 2.5]] {
        within_the_exact_rationals(
            |form, net| {
                let w = net.w.eval(0.5, 0.5);
                let p = core::array::from_fn(|k| net.h[k].eval(0.5, 0.5) / w + off[k]);
                form.field_about(net, p).unwrap()
            },
            1e-11,
        );
    }
}

/// A plane's field along each edge of a net, summed exactly (row PF1858,
/// [`Implicit::plane_edge`]): no less than the exact coefficients there (`scx_testkit::rat`)
/// and within a few units in the last place of the largest; 0 to underflow along an edge
/// that lies in the plane; `None` for the other kinds.
#[test]
fn a_planes_field_along_an_edge_is_bounded_exactly() {
    let (forms, nets) = forms_and_nets();
    for (ns, ne) in &nets {
        let net = Net::of(ns, ne).unwrap();
        let (du, dv) = net.w.degrees();
        for (fs, f, _, shape) in &forms {
            let form = Implicit::of(fs).unwrap();
            if !matches!(shape, Shape::Plane) {
                assert_eq!(form.plane_edge(&net, 0), None);
                continue;
            }
            let o = f.origin();
            let z = *f.z();
            for k in 0..4 {
                let at: Vec<(usize, usize)> = match k {
                    0 => (0..=dv).map(|j| (0, j)).collect(),
                    1 => (0..=dv).map(|j| (du, j)).collect(),
                    2 => (0..=du).map(|i| (i, 0)).collect(),
                    _ => (0..=du).map(|i| (i, dv)).collect(),
                };
                let mut most = rat(0.0);
                for (i, j) in at {
                    let x = i * (dv + 1) + j;
                    let w = rat(net.w.coefficients()[x]);
                    let c = |h: &Bernstein2, o: f64| &rat(h.coefficients()[x]) - &(&rat(o) * &w);
                    let lz = &(&(&rat(z.x) * &c(&net.h[0], o.x))
                        + &(&rat(z.y) * &c(&net.h[1], o.y)))
                        + &(&rat(z.z) * &c(&net.h[2], o.z));
                    let a = lz.abs();
                    if a > most {
                        most = a;
                    }
                }
                let got = form.plane_edge(&net, k).unwrap();
                assert!(rat(got) >= most, "{k}: {got} {}", most.to_f64());
                assert!(got <= most.to_f64() * (1.0 + 1e-14) + 1e-300, "{k}: {got}");
            }
        }
    }
    // A net whose edge `v = 0` lies on the plane `z = 0`: exactly 0 there, rounded up.
    let form = Implicit::of(&Surface::Plane(Plane::new(frame(
        [0.0; 3],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
    ))))
    .unwrap();
    let leaning = Surface::Plane(Plane::new(frame(
        [0.5, 0.0, 0.0],
        [0.0, 0.6, 0.8],
        [1.0, 0.0, 0.0],
    )));
    let net = Net::of(&leaning, &rect(-1.0, 0.0, 2.0, 3.0)).unwrap();
    assert!(form.plane_edge(&net, 2).unwrap() <= 2.0 * f64::MIN_POSITIVE);
    assert!(form.plane_edge(&net, 3).unwrap() > 1.0);
}

/// About a point of the patch, over a small net there, the field's bound is of the net's
/// own size: for a sphere tangent to a cylinder (Viviani's node, research 73 §26.2 decision
/// 7) the plain field's rounding is of the form's size (`r^2`), about the node it is
/// millions of times smaller.
#[test]
fn the_field_about_a_point_rounds_at_the_nets_size() {
    let sphere = Surface::Sphere(
        Sphere::new(
            frame([0.0; 3], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]),
            mm(2.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    // The node at (2, 0, 0) is the cylinder's `u = pi`, `v = 0` (a knot of its NURBS form).
    let cyl = Surface::Cylinder(
        Cylinder::new(
            frame([1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [-1.0, 0.0, 0.0]),
            mm(1.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let form = Implicit::of(&sphere).unwrap();
    // As the SM0 case takes it: the cylinder's NURBS form, a piece beside the node.
    let (cyl, _) = nurbs(&cyl, rect(0.0, -2.5, TAU, 2.5));
    let h = 1.0 / 4096.0;
    let uv = rect(
        core::f64::consts::PI,
        -h,
        core::f64::consts::PI + 2.0 * h,
        h,
    );
    let net = Net::of(&cyl, &uv).unwrap();
    let plain = form.field(&net).unwrap();
    let w = net.w.eval(0.5, 0.5);
    let p = core::array::from_fn(|k| net.h[k].eval(0.5, 0.5) / w);
    let about = form.field_about(&net, p).unwrap();
    assert!(
        about.err * 1e6 < plain.err,
        "{} vs {}",
        about.err,
        plain.err
    );
    assert!(
        about.err < 1e-12 * about.f.max_abs_coefficient(),
        "{about:?}"
    );
}

/// The public value and gradient over a box in space (row `BL7a`'s crossing test): at a
/// point on each kind's surface (tilted, both senses) the value is a rounding off zero; over
/// a small box about it the value holds the value at each corner and the gradient holds a
/// central difference of the value.
#[test]
fn the_value_and_gradient_over_a_box_hold_the_point_forms() {
    use scx_num::interval::Ivl;
    let f = tilted([0.25, -0.5, 0.75]);
    for sense in [Sense::Forward, Sense::Reversed] {
        let surfaces = [
            Surface::Plane(Plane::new(f)),
            Surface::Cylinder(Cylinder::new(f, mm(1.25), sense).unwrap()),
            Surface::Cone(Cone::new(f, mm(0.75), 0.3, sense).unwrap()),
            Surface::Sphere(Sphere::new(f, mm(2.5), sense).unwrap()),
            Surface::Torus(Torus::new(f, mm(3.0), mm(1.25), sense).unwrap()),
        ];
        for s in &surfaces {
            let form = Implicit::of(s).unwrap();
            let p = s.point(Point2::new(0.7, 0.4));
            let at = |q: Point3| Vec3::new(Ivl::from(q.x), Ivl::from(q.y), Ivl::from(q.z));
            let v = form.value(at(p));
            assert!(v.lo.abs().max(v.hi.abs()) <= 1e-12 * 100.0, "{s:?}: {v:?}");
            let r = 0.01;
            let bx = Vec3::new(
                Ivl::new(p.x - r, p.x + r),
                Ivl::new(p.y - r, p.y + r),
                Ivl::new(p.z - r, p.z + r),
            );
            let over = form.value(bx);
            for c in 0..8 {
                let pick = |bit: i32, x: f64| if c & (1 << bit) == 0 { x - r } else { x + r };
                let q = Point3::new(pick(0, p.x), pick(1, p.y), pick(2, p.z));
                let w = form.value(at(q));
                assert!(
                    over.lo <= w.lo && w.hi <= over.hi,
                    "{s:?}: {w:?} not in {over:?}"
                );
            }
            let g = form.grad(bx);
            let h = 1e-6;
            let axes = [
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            ];
            for (i, e) in axes.into_iter().enumerate() {
                let d =
                    (form.value(at(p + e * h)).mid() - form.value(at(p - e * h)).mid()) / (2.0 * h);
                let gi = [g.x, g.y, g.z][i];
                assert!(
                    gi.lo - 1e-6 <= d && d <= gi.hi + 1e-6,
                    "{s:?} axis {i}: {d} not in {gi:?}"
                );
            }
        }
    }
}

// --- the SM0 truths ---------------------------------------------------------------------

/// A case: the pair, the two surfaces' distances, and points on the true curves.
struct Case {
    name: &'static str,
    pair: [(Surface, Extent2d); 2],
    surfs: [Surf; 2],
    samples: Vec<Point3>,
}

fn truth_case(
    name: &'static str,
    pair: [(Surface, Extent2d); 2],
    t: &Truth,
    keep: impl Fn(Point3) -> bool,
    to_pair: impl Fn([f64; 3]) -> [f64; 3],
) -> Case {
    Case {
        name,
        pair,
        surfs: [t.a, t.b],
        samples: t
            .curves
            .iter()
            .flat_map(|c| c.samples(400))
            .map(|p| p3(to_pair(p)))
            .filter(|&p| keep(p))
            .collect(),
    }
}

fn cases() -> Vec<Case> {
    let mut out = Vec::new();
    let z = |o: [f64; 3]| frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);

    // An analytic sphere of radius 3 against a NURBS plane at z = 1: the sphere's quadric.
    let sphere = Surface::Sphere(Sphere::new(z([0.0; 3]), mm(3.0), Sense::Forward).unwrap());
    let plane = Surface::Plane(Plane::new(z([0.0, 0.0, 1.0])));
    let r = 8.0_f64.sqrt();
    out.push(Case {
        name: "sphere vs nurbs plane",
        pair: [
            (sphere, rect(0.0, 0.0, 1.0, 1.0)),
            nurbs(&plane, rect(-5.0, -5.0, 5.0, 5.0)),
        ],
        surfs: [
            Surf::Sphere {
                centre: [0.0; 3],
                radius: 3.0,
            },
            Surf::Plane {
                point: [0.0, 0.0, 1.0],
                normal: [0.0, 0.0, 1.0],
            },
        ],
        samples: (0..400)
            .map(|i| {
                let (s, c) = fmath::sin_cos(TAU * f64::from(i) / 400.0);
                Point3::new(r * c, r * s, 1.0)
            })
            .collect(),
    });

    // A NURBS sphere against an analytic plane: the plane's form.
    let nsp = nurbs_sphere_and_plane();
    out.push(Case {
        name: "nurbs sphere vs plane",
        pair: nsp,
        surfs: [
            Surf::Sphere {
                centre: [0.0; 3],
                radius: 3.0,
            },
            Surf::Plane {
                point: [0.0, 0.0, 1.0],
                normal: [0.0, 0.0, 1.0],
            },
        ],
        samples: (0..400)
            .map(|i| {
                let (s, c) = fmath::sin_cos(TAU * f64::from(i) / 400.0);
                Point3::new(r * c, r * s, 1.0)
            })
            .collect(),
    });

    // The pin's tpipe: both analytic, no closed form. The truth's first cylinder (radius
    // 1.5, axis z) is the branch along y; its second (radius 2, axis x) the pipe along z:
    // truth (x, y, z) is tpipe (y, z, x), the surfaces given in tpipe's place. The branch
    // runs over y >= 0 only.
    let t = cylinders_perpendicular(1.5, 2.0, 0.0).unwrap();
    let mut case = truth_case("tpipe", tpipe(), &t, |p| p.y >= 0.0, |[x, y, z]| [y, z, x]);
    case.surfs = [
        Surf::Cylinder {
            point: [0.0; 3],
            axis: [0.0, 0.0, 1.0],
            radius: 2.0,
        },
        Surf::Cylinder {
            point: [0.0; 3],
            axis: [0.0, 1.0, 0.0],
            radius: 1.5,
        },
    ];
    out.push(case);

    // An analytic sphere against a NURBS sphere: one circle.
    let (c1, c2) = ([0.0; 3], [1.5, 0.5, 0.25]);
    let t = sphere_sphere(c1, 2.0, c2, 1.75).unwrap();
    let s1 = Surface::Sphere(Sphere::new(z(c1), mm(2.0), Sense::Forward).unwrap());
    let s2 = Surface::Sphere(Sphere::new(z(c2), mm(1.75), Sense::Forward).unwrap());
    out.push(truth_case(
        "sphere vs nurbs sphere",
        [
            (s1, rect(0.0, 0.0, 1.0, 1.0)),
            nurbs(&s2, rect(0.0, 0.0, 1.0, 1.0)),
        ],
        &t,
        |_| true,
        |p| p,
    ));

    // Parallel cylinders e = 1.2 apart, one a NURBS image: two lines.
    let t = cylinders_parallel(1.0, 1.0, 1.2, 2.0).unwrap();
    let c1 = Surface::Cylinder(Cylinder::new(z([0.0; 3]), mm(1.0), Sense::Forward).unwrap());
    let c2 = Surface::Cylinder(Cylinder::new(z([1.2, 0.0, 0.0]), mm(1.0), Sense::Forward).unwrap());
    out.push(truth_case(
        "cylinder vs nurbs cylinder",
        [
            (c1, rect(0.0, -2.0, TAU, 2.0)),
            nurbs(&c2, rect(0.0, -2.0, TAU, 2.0)),
        ],
        &t,
        |_| true,
        |p| p,
    ));

    // A torus against a NURBS plane parallel to its axis: two spiric ovals, the quartic form.
    let t = torus_plane_parallel(3.0, 1.0, 1.0).unwrap();
    let torus = Surface::Torus(Torus::new(z([0.0; 3]), mm(3.0), mm(1.0), Sense::Forward).unwrap());
    let plane = Surface::Plane(Plane::new(frame(
        [0.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
    )));
    out.push(truth_case(
        "torus vs nurbs plane",
        [
            (torus, rect(0.0, 0.0, 1.0, 1.0)),
            nurbs(&plane, rect(-5.0, -2.0, 5.0, 2.0)),
        ],
        &t,
        |_| true,
        |p| p,
    ));
    out
}

/// Every branch's vertices lie on both surfaces within its certificate, its pcurves map
/// onto it within theirs, and every truth sample lies within the accuracy of a chord.
#[test]
fn the_field_path_traces_the_sm0_truths() {
    for case in cases() {
        let t = trace(&case.pair, &mut Budget::unlimited())
            .unwrap_or_else(|e| panic!("{}: {e:?}", case.name));
        assert!(
            t.nodes
                .iter()
                .all(|n| matches!(n.kind, NodeKind::Seam | NodeKind::Pole)),
            "{}",
            case.name
        );
        holds(&case, &t);
    }
}

/// The branches of `t` against the truth of `case`: on both surfaces within their
/// certificates, the pcurves within theirs, every truth sample within the accuracy of a
/// chord; no touch or coincident piece.
fn holds(case: &Case, t: &Traced) {
    holds_with(case, t, ACC);
}

/// [`holds`] with the certificates' bound allowed up to `cap`; the curve is still held on
/// both closed-form surfaces within the accuracy at every vertex and span middle (and
/// within its certificate where that is tighter).
fn holds_with(case: &Case, t: &Traced, cap: f64) {
    assert!(!t.branches.is_empty(), "{}", case.name);
    assert!(
        t.touches.is_empty() && t.coincident.is_empty(),
        "{}",
        case.name
    );
    let mut chords = Vec::new();
    for b in &t.branches {
        let bound = b.certificate.curve.to_surfaces().mm();
        assert!(bound <= cap, "{}: {bound}", case.name);
        let held = bound.min(ACC);
        let c = &b.curve;
        // A cubic through the vertices (a span may stay a chord): the vertices are at the
        // distinct knots; the curve is held at them and at each span's middle.
        assert_eq!(c.degree(), 3, "{}", case.name);
        let mut knots: Vec<f64> = c.knots().to_vec();
        knots.dedup();
        let mut at = Vec::new();
        for w in knots.windows(2) {
            at.push(w[0]);
            at.push(0.5 * (w[0] + w[1]));
        }
        at.extend(knots.last().copied());
        // The curve itself, 128 points a span (a chord's sag below the bar's rounding), for
        // the samples' distance.
        let mut pts: Vec<Point3> = Vec::new();
        for w in knots.windows(2) {
            for i in 0..128 {
                let t = w[0] + (w[1] - w[0]) * f64::from(i) / 128.0;
                pts.push(p3(c.point(t, Approach::Above).unwrap()));
            }
        }
        pts.extend(
            knots
                .last()
                .map(|&k| p3(c.point(k, Approach::Below).unwrap())),
        );
        for &k in &at {
            let p = p3(c.point(k, Approach::Above).unwrap());
            let r = case.surfs[0]
                .distance([p.x, p.y, p.z])
                .abs()
                .max(case.surfs[1].distance([p.x, p.y, p.z]).abs());
            assert!(r <= held + 1e-12, "{}: {r} > {held}", case.name);
            for (side, pc) in b.pcurves.iter().enumerate() {
                let on = case.pair[side].0.point(pc.point(k));
                let within = match b.certificate.on_surface[side] {
                    OnSurface::Exact => 1e-12,
                    OnSurface::Within(l) => l.mm(),
                };
                assert!(
                    dist(on, p) <= within + 1e-12,
                    "{} side {side}: {} > {within}",
                    case.name,
                    dist(on, p)
                );
            }
        }
        chords.push(pts);
    }
    let far = case
        .samples
        .iter()
        .map(|&s| {
            chords
                .iter()
                .flat_map(|pl| pl.windows(2).map(|w| point_segment(s, w[0], w[1])))
                .fold(f64::INFINITY, f64::min)
        })
        .fold(0.0, f64::max);
    assert!(
        far <= 2.0 * ACC,
        "{}: a truth sample {far} from the trace",
        case.name
    );
}

/// Two equal perpendicular cylinders with axes a hair apart (brep-bench's
/// `equal-cylinders-crossing-a-hair-apart`) at a Boolean's resolution and bar: the loop
/// crosses the first cylinder's seam twice, and each cut there lies on the chord it cuts,
/// so its branches keep the chord's bound and pass the bar (the cut placed on the surface
/// counted the sag twice: 5.018e-6 against 5e-6). The curve holds the exact cylinders
/// within its certificate, and every closed-form sample lies on the trace within the bar.
#[test]
fn a_seam_cut_keeps_its_chords_bound_at_a_booleans_bar() {
    let (r, e) = (3.5, 2e-4);
    let t = cylinders_perpendicular(r, r, e).unwrap();
    let a = Surface::Cylinder(
        Cylinder::new(
            frame([0.0, 0.0, -7.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(r),
            Sense::Forward,
        )
        .unwrap(),
    );
    let b = Surface::Cylinder(
        Cylinder::new(
            frame([-7.0, e, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            mm(r),
            Sense::Forward,
        )
        .unwrap(),
    );
    let ext = rect(0.0, 0.0, TAU * r, 14.0);
    let res = Resolution::new(mm(1e-5)).unwrap();
    let bar = res.approx().mm();
    let traced = intersect(
        &a,
        &ext,
        &b,
        &ext,
        [Accuracy::ZERO; 2],
        res,
        res.approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(
        traced.nodes.iter().any(|n| n.kind == NodeKind::Seam),
        "{traced:?}"
    );
    let mut pts = Vec::new();
    let mut lines: Vec<Vec<Point3>> = Vec::new();
    for br in &traced.branches {
        let bound = br.certificate.curve.to_surfaces().mm();
        assert!(bound <= bar, "{bound} > {bar}");
        let c = &br.curve;
        let mut knots: Vec<f64> = c.knots().to_vec();
        knots.dedup();
        for &k in &knots {
            let p = p3(c.point(k, Approach::Above).unwrap());
            let off =
                t.a.distance([p.x, p.y, p.z])
                    .abs()
                    .max(t.b.distance([p.x, p.y, p.z]).abs());
            assert!(off <= bound, "{off} > {bound}");
            pts.push(p);
        }
        // The curve itself, 16 chords to a knot span: far finer than its bend.
        let mut line = Vec::new();
        for w in knots.windows(2) {
            for i in 0..16 {
                let u = w[0] + (w[1] - w[0]) * f64::from(i) / 16.0;
                line.push(p3(c.point(u, Approach::Above).unwrap()));
            }
        }
        if let Some(&k) = knots.last() {
            line.push(p3(c.point(k, Approach::Below).unwrap()));
        }
        lines.push(line);
    }
    // Every closed-form sample lies on the trace within the bar, so no piece is missed.
    // The vertices need not be dense: QK3a spaces them by each arc's own bend, a chord
    // of up to a few millimetres where the loop is straight.
    let far = t
        .curves
        .iter()
        .flat_map(|cv| cv.samples(100))
        .map(|q| {
            lines
                .iter()
                .flat_map(|l| l.windows(2).map(|w| point_segment(p3(q), w[0], w[1])))
                .fold(f64::INFINITY, f64::min)
        })
        .fold(0.0, f64::max);
    assert!(far <= 2.0 * bar, "a truth sample {far} from the trace");
}

/// PF1528: a cylinder r 24 about `z` (its seam at `+x`) and a cylinder across it near the
/// seam, as a spline, at a Boolean's resolution and bar. The loop crosses the seam twice; the
/// field path cuts its runs there on the trace's chord, off both surfaces by up to the chord's
/// sag (about 2e-7 here). The proof solves each such end on the seam line, so every end at a
/// seam node lies on both exact cylinders to rounding, each run proves, and the answer owes
/// nothing: no dense-cubic fallback (PF1216, `Owed::ScxRetry`).
#[test]
fn a_seam_crossing_ends_on_both_surfaces_and_owes_nothing() {
    let res = Resolution::new(mm(1e-5)).unwrap();
    let r = 24.0;
    let a = Surface::Cylinder(
        Cylinder::new(
            frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(r),
            Sense::Forward,
        )
        .unwrap(),
    );
    let ae = rect(0.0, 0.0, TAU * r, 25.0);
    for (rb, tilt, dy) in [(3.0, 0.05, 0.1), (8.0, 0.3, 0.0), (1.0, 0.0, 0.37)] {
        let z = [1.0, tilt, 0.1 * tilt];
        let b = Surface::Cylinder(
            Cylinder::new(
                frame([0.0, dy, 12.0], z, [0.0, 0.0, 1.0]),
                mm(rb),
                Sense::Forward,
            )
            .unwrap(),
        );
        let (b, be) = nurbs(&b, rect(0.0, 0.0, TAU * rb, 40.0));
        let t = intersect(
            &a,
            &ae,
            &b,
            &be,
            [Accuracy::ZERO; 2],
            res,
            res.approx(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(t.owed, None, "rb {rb}");
        let axis = Vec3::new(z[0], z[1], z[2]).normalized().unwrap().as_vec();
        let off = |p: Point3| {
            let d = p - p3([0.0, dy, 12.0]);
            let on_a = (fmath::hypot(p.x, p.y) - r).abs();
            on_a.max(((d - axis * d.dot(axis)).length() - rb).abs())
        };
        let mut ends = 0;
        for br in &t.branches {
            let crate::general::Ends::Open { start, end } = br.ends else {
                continue;
            };
            let k = br.curve.knots();
            let (lo, hi) = (k[0], k[k.len() - 1]);
            for (e, at, side) in [(start, lo, Approach::Above), (end, hi, Approach::Below)] {
                let crate::general::End::Node(n) = e else {
                    continue;
                };
                if t.nodes[n].kind != NodeKind::Seam {
                    continue;
                }
                let p = p3(br.curve.point(at, side).unwrap());
                assert!(off(p) <= 1e-12, "rb {rb}: a seam end {:e} off", off(p));
                ends += 1;
            }
        }
        assert!(ends >= 2, "rb {rb}: {ends} seam ends");
    }
}

/// PF2324: a crossing that clips a corner of a patch's extent within the coincidence is that
/// corner point, not a branch. A cylinder r 5 about the axis `(0, 1, 1) / sqrt 2` meets the
/// plane `x = 3` (a spline, `u = y`, `v = z`) in the two lines `y - z = +-k`, `k = sqrt 32`.
/// The patch's extent `y <= k + d`, `z >= 0` holds the line `y - z = k` only over its corner,
/// `d sqrt 2` long. At a Boolean's resolution (1e-5) and bar, a clip of 1.4e-8 lies within the
/// resolution and the coincidence of the corner: no branch there but one touch at the corner
/// (PF2114 Q1: an empty answer there would be a false proof, PF1073), and the answer owes nothing
/// (main wrote it as the dense cubic after the march's refusal, `Owed::ScxRetry`, PF1216). A
/// clip of 1.4e-3 is a branch the march proves. The line `y - z = -k` is a long branch either
/// way. (A clip past the resolution but within the coincidence stays a branch: PF2280's
/// `an_arc_clipping_a_faces_corner_stays_a_crossing`.)
#[test]
fn a_crossing_that_clips_a_corner_within_the_coincidence_is_the_corner_point() {
    let res = Resolution::new(mm(1e-5)).unwrap();
    let zone = res.approx();
    let k = 32.0_f64.sqrt();
    let s = 0.5_f64.sqrt();
    let a = Surface::Cylinder(
        Cylinder::new(
            frame([0.0, 0.0, 0.0], [0.0, s, s], [1.0, 0.0, 0.0]),
            mm(5.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let ae = rect(0.0, -30.0, TAU * 5.0, 30.0);
    for (d, corner) in [(1e-8, false), (1e-3, true)] {
        let top = k + d;
        let (b, be) = nurbs(&flat_x(3.0), rect(top - 10.0, 0.0, top, 10.0));
        let t = intersect(
            &a,
            &ae,
            &b,
            &be,
            [Accuracy::ZERO; 2],
            res,
            zone,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(t.owed, None, "d {d}");
        let at = p3([3.0, top, 0.0]);
        let near = |p: Point3| dist(p, at) <= 2.0 * d + zone.mm();
        // The corner's touch, within the clip's length of the corner point.
        assert_eq!(
            t.touches.len(),
            usize::from(!corner),
            "d {d}: {:?}",
            t.touches
        );
        for tc in &t.touches {
            assert!(near(tc.point), "d {d}: touch at {:?}", tc.point);
        }
        let mut at_corner = 0;
        let mut long = 0;
        for br in &t.branches {
            let kn = br.curve.knots();
            let (lo, hi) = (kn[0], kn[kn.len() - 1]);
            let p0 = p3(br.curve.point(lo, Approach::Above).unwrap());
            let p1 = p3(br.curve.point(hi, Approach::Below).unwrap());
            if near(p0) && near(p1) {
                at_corner += 1;
            } else {
                // every end of the long branch is on the line y - z = -k
                for p in [p0, p1] {
                    assert!((p.y - p.z + k).abs() <= 1e-9, "d {d}: an end {p:?}");
                }
                long += 1;
            }
        }
        assert_eq!(long, 1, "d {d}: {:?}", t.branches.len());
        assert_eq!(at_corner, usize::from(corner), "d {d}");
    }
}

/// A flat patch that crosses both nappes of a cone's implicit form is traced on the cone's
/// own nappe, whichever way the cone opens and whichever way it runs along its frame (a
/// mirrored cone is the reversed kind). The check that drops the other nappe (#24728) must
/// not read the axis the wrong way and drop this one.
#[test]
fn a_cone_is_met_on_its_own_nappe_alone() {
    let patch = nurbs(&flat_x(1.0), rect(-5.0, -5.0, 5.0, 5.0));
    for sense in [Sense::Forward, Sense::Reversed] {
        for half in [0.7, -0.7] {
            let f = frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let c = Cone::new(f, mm(0.5), half, sense).unwrap();
            let pole = c.pole();
            // The way the surface runs from its apex.
            let up = half.signum() * sense.sign();
            let far = pole.v + 8.0 * half.signum();
            let e = rect(0.0, pole.v.min(far), 1.0, pole.v.max(far));
            let t = trace(
                &[patch.clone(), (Surface::Cone(c), e)],
                &mut Budget::unlimited(),
            )
            .unwrap();
            let mut pts = 0;
            for br in &t.branches {
                for &k in br.curve.knots() {
                    let p = p3(br.curve.point(k, Approach::Above).unwrap());
                    assert!((p.z - pole.point.z) * up > 1.0, "{sense:?} {half}: {p:?}");
                    pts += 1;
                }
            }
            assert!(pts > 2, "{sense:?} {half}: {t:?}");
        }
    }
}

/// A full cone whose apex lies on a cylinder's wall, its axis along the wall's ruling
/// (cylinder of radius 8 about z; the cone's base, radius 5, on `z = 0` about `(8, 0, 0)`,
/// its apex `(8, 0, 5)`), its extent running to the apex (row PF1824). The cone is the net
/// side, and its apex row is a net pole on the field side, as a NURBS net's collapsed side
/// is: the two curves `x = 8 - (5 - z)^2 / 16`, `y = +-sqrt(64 - x^2)` run up to the apex
/// and end there. Every knot point lies on both surfaces, and the branches reach the apex
/// and the base.
#[test]
fn a_cone_whose_apex_is_on_the_field_side_is_traced_to_its_apex() {
    let wall = Cylinder::new(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(8.0),
        Sense::Forward,
    )
    .unwrap();
    let c = Cone::new(
        frame([8.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(5.0),
        -core::f64::consts::FRAC_PI_4,
        Sense::Forward,
    )
    .unwrap();
    let pole = c.pole();
    assert!(dist(pole.point, p3([8.0, 0.0, 5.0])) < 1e-12, "{pole:?}");
    let t = trace(
        &[
            (Surface::Cylinder(wall), rect(0.0, 0.0, TAU * 8.0, 10.0)),
            (Surface::Cone(c), rect(0.0, 0.0, 1.0, pole.v)),
        ],
        &mut Budget::unlimited(),
    )
    .unwrap();
    let tol = zone().mm();
    let (mut apex, mut base) = (f64::INFINITY, f64::INFINITY);
    for br in &t.branches {
        for &k in br.curve.knots() {
            let p = p3(br.curve.point(k, Approach::Above).unwrap());
            let (x, y, z) = (p.x, p.y, p.z);
            assert!(
                (fmath::hypot(x, y) - 8.0).abs() <= tol,
                "off the wall: {p:?}"
            );
            assert!(
                (fmath::hypot(x - 8.0, y) - (5.0 - z)).abs() <= tol,
                "off the cone: {p:?}"
            );
            apex = apex.min(dist(p, pole.point));
            base = base.min(z.abs());
        }
    }
    assert!(apex <= tol, "no branch reaches the apex: {apex}");
    assert!(base <= tol, "no branch reaches the base: {base}");
}

/// The plane `x = at`.
fn flat_x(at: f64) -> Surface {
    Surface::Plane(Plane::new(frame(
        [at, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    )))
}

// --- coincidence ------------------------------------------------------------------------

fn flat(o: [f64; 3]) -> Surface {
    Surface::Plane(Plane::new(frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])))
}

/// The closed forms' answer for the same two analytic planes.
fn closed(a: &Surface, ae: &Extent2d, b: &Surface, be: &Extent2d) -> Vec<Overlap> {
    match analytic::intersect(a, ae, b, be, acc(), res()) {
        Closed::Solved(Intersection::Coincident(o)) => o,
        Closed::Solved(Intersection::Empty) => Vec::new(),
        other => panic!("{other:?}"),
    }
}

/// The polygon's vertices, rounded to a picometre and sorted: equal as sets.
fn corners(p: &[Point2]) -> Vec<[i64; 2]> {
    #[allow(clippy::cast_possible_truncation)]
    let r = |x: f64| (x * 1e9).round() as i64;
    let mut v: Vec<[i64; 2]> = p.iter().map(|q| [r(q.x), r(q.y)]).collect();
    v.sort_unstable();
    v.dedup();
    v
}

/// A NURBS plane on an analytic one: overlapping, the overlap is coincident and no curve,
/// as the closed forms give it for two analytic planes; abutting along an edge, or beside
/// it with a gap, they agree with the closed forms too (a zero-width overlap or nothing).
#[test]
fn a_coincident_patch_is_told_from_a_coplanar_neighbour() {
    let a = flat([0.0; 3]);
    let ae = rect(-1.0, -1.0, 1.0, 1.0);
    for (name, be, area) in [
        ("overlapping", rect(0.0, 0.0, 2.0, 2.0), true),
        ("abutting", rect(1.0, -1.0, 2.0, 1.0), false),
        ("beside", rect(1.5, -1.0, 3.0, 1.0), false),
    ] {
        let want = closed(&a, &ae, &a, &be);
        let pair = [(a.clone(), ae), nurbs(&a, be)];
        let t = trace(&pair, &mut Budget::unlimited()).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert!(
            t.branches.is_empty() && t.touches.is_empty(),
            "{name}: {t:?}"
        );
        assert_eq!(t.coincident.len(), want.len(), "{name}: {t:?}");
        for (got, want) in t.coincident.iter().map(polygon).zip(&want) {
            assert_eq!(corners(&got.on_a), corners(&want.on_a), "{name}");
            assert_eq!(corners(&got.on_b), corners(&want.on_b), "{name}");
        }
        if area {
            assert_eq!(
                corners(&polygon(&t.coincident[0]).on_a),
                corners(&[
                    Point2::new(0.0, 0.0),
                    Point2::new(1.0, 0.0),
                    Point2::new(1.0, 1.0),
                    Point2::new(0.0, 1.0),
                ]),
                "{name}"
            );
        }
    }
}

/// The polygon of a region a plane and a NURBS share.
fn polygon(r: &SharedRegion) -> &Overlap {
    match r {
        SharedRegion::Polygon(o) => o,
        SharedRegion::InBothFaces(_) => panic!("{r:?}"),
    }
}

/// A NURBS plane parallel to an analytic one: half the accuracy off, one surface (the
/// whole overlap coincident); three times it off, apart (nothing).
#[test]
fn a_parallel_plane_is_coincident_only_within_the_accuracy() {
    let a = flat([0.0; 3]);
    let ae = rect(-1.0, -1.0, 1.0, 1.0);
    let be = rect(-2.0, -2.0, 2.0, 2.0);
    let near = [(a.clone(), ae), nurbs(&flat([0.0, 0.0, 0.5 * ACC]), be)];
    let t = trace(&near, &mut Budget::unlimited()).unwrap();
    assert_eq!(t.coincident.len(), 1, "{t:?}");
    assert!(t.branches.is_empty());
    let far = [(a, ae), nurbs(&flat([0.0, 0.0, 3.0 * ACC]), be)];
    assert!(trace(&far, &mut Budget::unlimited()).unwrap().is_empty());
}

/// A patch of two spans along u and three along v, in the frame `f`: over `v` in `[1, 2]` it
/// lies in the frame's plane, and beside it rises by `rise` at its far rows.
fn part_in_plane(f: &Frame, rise: [f64; 2]) -> (Surface, Extent2d) {
    let z = [rise[0], 0.0, 0.0, rise[1]];
    let mut points = Vec::new();
    for u in [0.0, 1.0, 2.0] {
        for (v, z) in [0.0, 1.0, 2.0, 3.0].into_iter().zip(z) {
            let p = f.to_affine().apply(Point3::new(u, v, z));
            points.push([p.x, p.y, p.z]);
        }
    }
    let n = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap(),
        PointNet::new(3, 4, points).unwrap(),
        None,
    )
    .unwrap();
    (Surface::Nurbs(Arc::new(n)), rect(0.0, 0.0, 2.0, 3.0))
}

/// A strip of the patch in the plane is the coincident region, one part to a piece, whatever
/// lies beside it: its pieces' fields are rounding alone and are read as computed, as are the
/// edges they share with their neighbours ([`super::super::flat`]).
#[test]
fn a_strip_of_the_patch_in_the_plane_is_the_region() {
    let axes = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    for f in [axes, tilted([0.3, -0.7, 1.1])] {
        for rise in [[1.0, 1.0], [1.0, -1.0], [-0.5, -1.0]] {
            let plane = (Surface::Plane(Plane::new(f)), rect(-9.0, -9.0, 9.0, 9.0));
            let t = trace(&[plane, part_in_plane(&f, rise)], &mut Budget::unlimited())
                .unwrap_or_else(|e| panic!("{rise:?}: {e:?}"));
            let got: Vec<_> = t
                .coincident
                .iter()
                .map(|o| corners(&polygon(o).on_b))
                .collect();
            let piece = |u: f64| {
                let at = [(u, 1.0), (u + 1.0, 1.0), (u + 1.0, 2.0), (u, 2.0)];
                corners(&at.map(|(u, v)| Point2::new(u, v)))
            };
            assert_eq!(got, [piece(0.0), piece(1.0)], "{rise:?}");
        }
    }
}

/// The side wall of the feature-executive extrusions' base (row `PF1241`), as recorded: a
/// profile along `y = 10` from `x = 42` to the corner at `(0, 10)` (a quarter arc), then down
/// `x = 0`, extruded along `z` with `v = z` (degree 1, knot lines at `z = 0` and `z = 10`).
fn extrusion_wall() -> Surface {
    let profile = [
        ([42.122934917841405, 10.0], 1.0),
        ([25.06146745892071, 10.0], 1.0),
        ([8.0, 10.0], 1.0),
        ([5.0, 10.0], 1.0),
        ([2.0, 10.0], 1.0),
        (
            [-1.979898987322335e-15, 10.0],
            core::f64::consts::FRAC_1_SQRT_2,
        ),
        ([0.0, 8.0], 1.0),
        ([0.0, 4.0], 1.0),
        ([0.0, 0.0], 1.0),
        ([0.0, -17.061467458920713], 1.0),
        ([0.0, -34.122934917841434], 1.0),
    ];
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for ([x, y], w) in profile {
        for z in [-20.0, 0.0, 10.0, 30.0] {
            points.push([x, y, z]);
            weights.push(w);
        }
    }
    let n = NurbsSurface::new(
        KnotVector::new(
            2,
            vec![
                -9.164385002728995,
                -9.164385002728995,
                -9.164385002728995,
                7.897082456191729,
                7.897082456191729,
                10.89708245619173,
                10.89708245619173,
                12.42781618565209,
                12.42781618565209,
                16.42781618565209,
                16.42781618565209,
                33.489283644572815,
                33.489283644572815,
                33.489283644572815,
            ],
        )
        .unwrap(),
        KnotVector::new(1, vec![-20.0, -20.0, 0.0, 10.0, 30.0, 30.0]).unwrap(),
        PointNet::new(11, 4, points).unwrap(),
        Some(PointNet::new(11, 4, weights).unwrap()),
    )
    .unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// Row `PF1241` (the feature-executive extrusions' base less body): the wall's window, read
/// from its fitted pcurves, reaches a rounding past the knot lines the body's bottom and top
/// planes hold (`v` of `-4.4e-16` and `10 + 2.2e-13`). The window is moved onto the knot
/// lines ([`super::super::pieces::onto_knots`]), so each is the window's rim and is traced
/// as one, where the sliver past the knot stalled (`AlongRim`, on the wall's flat stretch
/// along the plane's own rim `y = 10`).
#[test]
fn a_window_a_rounding_past_the_knot_line_the_plane_holds_traces_it_as_its_rim() {
    let wall = (
        extrusion_wall(),
        rect(
            6.897082456191693,
            -4.440892098500649e-16,
            16.42781618565209,
            10.00000000000022,
        ),
    );
    for z in [0.0, 10.0] {
        let plane = (
            Surface::Plane(Plane::new(frame(
                [0.0, 0.0, z],
                [0.0, 0.0, 1.0],
                [1.0, 0.0, 0.0],
            ))),
            rect(0.0, 0.0, 10.0, 10.0),
        );
        let t = trace(&[wall.clone(), plane], &mut Budget::unlimited())
            .unwrap_or_else(|e| panic!("z {z}: {e:?}"));
        assert!(!t.branches.is_empty(), "z {z}: {t:?}");
        // Every branch is on the knot line: its vertices at height z.
        for br in &t.branches {
            for &p in br.curve.points() {
                assert!((p3(p).z - z).abs() <= ACC, "z {z}: {p:?}");
            }
        }
    }
}

/// `onto_knots` as it was before PF2311's shortcut: every strip read by the certified bound
/// of the partial across it.
fn onto_knots_by_bound(s: &Surface, extent: &Extent2d, acc: f64) -> Extent2d {
    let Surface::Nurbs(n) = s else {
        return *extent;
    };
    let thin = |axis: ParamAxis, a: f64, b: f64| -> bool {
        let strip = match axis {
            ParamAxis::U => Extent2d::from_bounds(a, extent.y_min(), b, extent.y_max()),
            ParamAxis::V => Extent2d::from_bounds(extent.x_min(), a, extent.x_max(), b),
        };
        let Some(jet) = strip.and_then(|e| s.jet1_over(e)) else {
            return false;
        };
        let across = match axis {
            ParamAxis::U => jet.su,
            ParamAxis::V => jet.sv,
        };
        (across.norm() * (Ivl::from(b) - Ivl::from(a))).hi <= acc
    };
    let snap = |axis: ParamAxis, lo: f64, hi: f64| -> (f64, f64) {
        let knots: Vec<f64> = n.knot_lines(axis, lo, hi).unwrap().map(|k| k.at).collect();
        let (Some(&first), Some(&last)) = (knots.first(), knots.last()) else {
            return (lo, hi);
        };
        let lo2 = if thin(axis, lo, first) { first } else { lo };
        let hi2 = if thin(axis, last, hi) { last } else { hi };
        if lo2 < hi2 { (lo2, hi2) } else { (lo, hi) }
    };
    let (u0, u1) = snap(ParamAxis::U, extent.x_min(), extent.x_max());
    let (v0, v1) = snap(ParamAxis::V, extent.y_min(), extent.y_max());
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap_or(*extent)
}

/// PF2311: `onto_knots` tells a strip whose sides lie apart from a thin one without the
/// partial's bound, and gives the window the bound alone gives, bit for bit: on the PF1241
/// wall, windows whose ends lie a rounding, a hair, a little and far from its knot lines
/// (`u` at its first and last inner knots, `v` at 0 and 10), at accuracies from exact to coarse.
#[test]
fn a_window_moves_onto_its_knots_as_the_partials_bound_alone_moves_it() {
    let wall = extrusion_wall();
    let offsets = [0.0, 4.4e-16, 2.2e-13, 1e-9, 1e-6, 1e-3, 0.5, 3.0];
    let mut moved = 0;
    for acc in [0.0_f64, 1e-9, 1e-6, 1e-3, 1.0] {
        let accuracy = Accuracy::new(mm(acc.max(1e-300))).unwrap();
        let acc = accuracy.length().mm();
        for &du in &offsets {
            for &dv in &offsets {
                for sign in [-1.0, 1.0] {
                    let e = rect(
                        7.897_082_456_191_729 - sign * du,
                        -sign * dv,
                        16.427_816_185_652_09 + sign * du,
                        10.0 + sign * dv,
                    );
                    let got = onto_knots(&wall, &e, accuracy);
                    let want = onto_knots_by_bound(&wall, &e, acc);
                    assert_eq!(format!("{got:?}"), format!("{want:?}"), "{e:?} at {acc}");
                    moved += usize::from(got != e);
                }
            }
        }
    }
    assert!(moved > 0, "no window moved");
}

/// PF3625: a window moved onto its knots is kept with the store by the surface, the window
/// and the accuracy, and a later ask of the same three reads the bits made afresh: the PF2311
/// windows on the PF1241 wall, each asked three times on one store, one entry a window and
/// accuracy. (A face's asks repeat its windows against each box of the other face; on a
/// dense net the strip bound was worked out again for each.)
#[test]
fn a_kept_window_on_its_knots_is_the_one_made_afresh() {
    let wall = extrusion_wall();
    let offsets = [0.0, 4.4e-16, 2.2e-13, 1e-9, 1e-3, 3.0];
    let mut store = CellStore::default();
    let mut asked = std::collections::BTreeSet::new();
    let mut moved = 0;
    for acc in [0.0_f64, 1e-9, 1e-3] {
        let accuracy = Accuracy::new(mm(acc.max(1e-300))).unwrap();
        for &du in &offsets {
            for &dv in &offsets {
                let e = rect(
                    7.897_082_456_191_729 - du,
                    -dv,
                    16.427_816_185_652_09 + du,
                    10.0 + dv,
                );
                let want = onto_knots(&wall, &e, accuracy);
                for _ in 0..3 {
                    let got = kept_onto_knots(Some(&mut store), &wall, &e, accuracy);
                    assert_eq!(format!("{got:?}"), format!("{want:?}"), "{e:?} at {acc}");
                }
                moved += usize::from(want != e);
                asked.insert((
                    [e.x_min(), e.y_min(), e.x_max(), e.y_max()].map(f64::to_bits),
                    accuracy.length().mm().to_bits(),
                ));
            }
        }
    }
    assert!(moved > 0, "no window moved");
    assert_eq!(store.knotted.len(), asked.len());
}

// --- a patch beside the plane's extent --------------------------------------------------

/// A one-span patch in the plane `z = 0` with control points `rows[i][j]` (`i` along u) and
/// their weights, over `[0, 1]^2`.
fn in_plane<const M: usize>(rows: &[[[f64; 2]; M]], w: Option<Vec<f64>>) -> (Surface, Extent2d) {
    let knots = |n: usize| {
        let mut k = vec![0.0; n];
        k.resize(2 * n, 1.0);
        KnotVector::new(n - 1, k).unwrap()
    };
    let pts = rows.iter().flatten().map(|&[x, y]| [x, y, 0.0]).collect();
    let n = NurbsSurface::new(
        knots(rows.len()),
        knots(M),
        PointNet::new(rows.len(), M, pts).unwrap(),
        w.map(|w| PointNet::new(rows.len(), M, w).unwrap()),
    )
    .unwrap();
    (Surface::Nurbs(Arc::new(n)), rect(0.0, 0.0, 1.0, 1.0))
}

/// The coincident parts of the plane over `[-1, 1]^2` and the patch, each as the plane's
/// uv and the patch's, the same in both operand orders; `None` where both orders refuse.
fn parts(patch: &(Surface, Extent2d)) -> Option<Vec<[Vec<Point2>; 2]>> {
    let plane = (flat([0.0; 3]), rect(-1.0, -1.0, 1.0, 1.0));
    let run = |pair: [(Surface, Extent2d); 2]| match trace(&pair, &mut Budget::unlimited()) {
        Ok(t) => {
            assert!(t.branches.is_empty() && t.touches.is_empty(), "{t:?}");
            Some(
                t.coincident
                    .iter()
                    .map(|o| polygon(o).clone())
                    .collect::<Vec<_>>(),
            )
        }
        Err(SsiError::Unresolved { .. }) => None,
        Err(e) => panic!("{e:?}"),
    };
    let ab = run([plane.clone(), patch.clone()]);
    let ba = run([patch.clone(), plane]);
    let ab = ab.map(|v| v.into_iter().map(|o| [o.on_a, o.on_b]).collect::<Vec<_>>());
    let ba = ba.map(|v| v.into_iter().map(|o| [o.on_b, o.on_a]).collect::<Vec<_>>());
    assert_eq!(ab, ba, "the operand order");
    if let Some(v) = &ab {
        for [on_plane, on_patch] in v {
            assert_eq!(on_plane.len(), on_patch.len());
            for (p, q) in on_plane.iter().zip(on_patch) {
                let d = dist(Point3::new(p.x, p.y, 0.0), patch.0.point(*q));
                assert!(d <= zone().mm(), "{p:?} {q:?}: {d}");
            }
        }
    }
    ab
}

/// The quadrilateral with a side on `y = y0` from `x0` to `x1` and the other from `far[0]`
/// to `far[1]`, not affine in its uv.
fn quad(
    y0: f64,
    [x0, x1]: [f64; 2],
    far: [[f64; 2]; 2],
    w: Option<Vec<f64>>,
) -> (Surface, Extent2d) {
    let [f0, f1] = far;
    in_plane(&[[[x0, y0], f0], [[x1, y0], f1]], w)
}

const FAR: [[f64; 2]; 2] = [[-0.2, 2.0], [0.3, 2.2]];

fn one(v: Option<Vec<[Vec<Point2>; 2]>>) -> [Vec<Point2>; 2] {
    let v = v.expect("answered");
    let [p] = v.as_slice() else {
        panic!("one part: {v:?}")
    };
    p.clone()
}

/// A patch not affine in its uv that touches a side of the plane's extent: one part of no
/// width over the stretch they share, cut at the extent's corner where it runs past it.
#[test]
fn a_patch_touching_a_side_is_a_part_of_no_width() {
    let [on, uv] = one(parts(&quad(1.0, [-0.5, 0.5], FAR, None)));
    assert_eq!(
        corners(&on),
        corners(&[Point2::new(-0.5, 1.0), Point2::new(0.5, 1.0)])
    );
    assert_eq!(
        corners(&uv),
        corners(&[Point2::new(0.0, 0.0), Point2::new(1.0, 0.0)])
    );
    let [on, uv] = one(parts(&quad(1.0, [0.5, 1.5], FAR, None)));
    assert_eq!(
        corners(&on),
        corners(&[Point2::new(0.5, 1.0), Point2::new(1.0, 1.0)])
    );
    assert_eq!(uv[0], Point2::new(0.0, 0.0));
    assert!((uv[1] - Point2::new(0.5, 0.0)).length() < 1e-6, "{uv:?}");
}

/// A patch that touches the side with one corner: one part of one vertex.
#[test]
fn a_patch_touching_at_a_corner_is_one_point() {
    let kite = in_plane(&[[[0.0, 1.0], [-0.4, 2.0]], [[0.4, 2.1], [0.0, 3.0]]], None);
    let [on, uv] = one(parts(&kite));
    assert_eq!(corners(&on), corners(&[Point2::new(0.0, 1.0)]));
    assert_eq!(corners(&uv), corners(&[Point2::new(0.0, 0.0)]));
}

/// The slack is the coincidence in the plane's uv: a gap under it is a touch and one over it
/// nothing; a reach into the extent under it is a touch, and over it an overlap with width,
/// which a patch not affine in its uv shares in both faces (PF686; it was refused before).
#[test]
fn the_slack_tells_a_touch_from_a_gap_and_an_overlap() {
    let r = zone().mm();
    let at = |y: f64| parts(&quad(y, [-0.5, 0.5], FAR, None));
    assert_eq!(at(1.0 + 1.1 * r), Some(Vec::new()));
    assert_eq!(one(at(1.0 + 0.9 * r))[0].len(), 2);
    assert_eq!(one(at(1.0 - 0.9 * r))[0].len(), 2);
    let deeper = quad(1.0 - 1.1 * r, [-0.5, 0.5], FAR, None);
    let at = beside_region(&deeper, rect(-1.0, -1.0, 1.0, 1.0));
    assert!(at.iter().any(|[p, q]| q.y == 0.0 && p.y < 1.0), "{at:?}");
}

/// The patch within the slack of the side may run past the stretch of its own side by the
/// slack and no more: with far points 3.5 past it, 8 off the side is a touch and a hundredth
/// off it is refused.
#[test]
fn a_shallow_patch_that_spreads_along_the_side_is_refused() {
    let wide = |d: f64| {
        parts(&quad(
            1.0,
            [-0.5, 0.5],
            [[-4.0, 1.0 + d], [4.0, 1.0 + d]],
            None,
        ))
    };
    assert_eq!(one(wide(8.0))[0].len(), 2);
    for d in [1e-2, 1e-4, 1e-5] {
        assert_eq!(wide(d), None, "{d}");
    }
}

/// The stretch's bound carries the ratio of the weights: far points 0.3 past the side's ends
/// and 1 off it are a part with weights 1 and 2, and not with 1 and 8. The rim's own answer
/// then stands for the latter: the shared stretch as one curve, between its ends.
#[test]
fn uneven_weights_are_in_the_stretch() {
    let with = |w: f64| {
        let far = [[-0.8, 2.0], [0.8, 2.0]];
        quad(1.0, [-0.5, 0.5], far, Some(vec![1.0, w, 1.0, w]))
    };
    assert_eq!(one(parts(&with(2.0)))[0].len(), 2);
    let plane = (flat([0.0; 3]), rect(-1.0, -1.0, 1.0, 1.0));
    for pair in [[plane.clone(), with(8.0)], [with(8.0), plane]] {
        let t = trace(&pair, &mut Budget::unlimited()).unwrap();
        assert!(t.coincident.is_empty() && t.touches.is_empty());
        assert_eq!(t.branches.len(), 1);
        let pts = t.branches[0].curve.points();
        let (mut lo, mut hi) = (f64::MAX, f64::MIN);
        for &[x, y, z] in pts {
            assert!((y - 1.0).abs() <= ACC && z.abs() <= ACC, "{x} {y} {z}");
            (lo, hi) = (lo.min(x), hi.max(x));
        }
        assert!(
            (lo + 0.5).abs() <= ACC && (hi - 0.5).abs() <= ACC,
            "{lo} {hi}"
        );
    }
}

/// A weight that is not positive takes the patch out of its control points' hull: nothing is
/// read from them. (A `NurbsSurface` refuses such a weight, and `Net::of` one that comes from
/// the arithmetic, so the net is made by hand.)
#[test]
fn a_weight_not_positive_is_not_read_by_its_hull() {
    let (patch, uv) = quad(1.0, [-0.5, 0.5], FAR, None);
    let mut net = Net::of(&patch, &uv).unwrap();
    let plane = Implicit::of(&flat([0.0; 3])).unwrap();
    assert_eq!(plane.local_points(&net).unwrap().len(), 4);
    for w in [0.0, -0.1, f64::NAN] {
        net.w = Bernstein2::new(1, 1, vec![1.0, 1.0, 1.0, w]).unwrap_or_else(|_| panic!("{w}"));
        assert!(plane.local_points(&net).is_none(), "{w}");
    }
}

/// The points beside the region a patch in the plane `z = 0` shares with it over `fe`, each
/// on the plane and on the patch, the same bits in both operand orders.
fn beside_region(patch: &(Surface, Extent2d), fe: Extent2d) -> Vec<[Point2; 2]> {
    let plane = (flat([0.0; 3]), fe);
    let run = |pair: [(Surface, Extent2d); 2]| {
        let t = trace(&pair, &mut Budget::unlimited()).unwrap();
        assert!(t.branches.is_empty() && t.touches.is_empty(), "{t:?}");
        match t.coincident.as_slice() {
            [SharedRegion::InBothFaces(at)] => at.clone(),
            other => panic!("{other:?}"),
        }
    };
    let ab = run([plane.clone(), patch.clone()]);
    let ba: Vec<[Point2; 2]> = run([patch.clone(), plane])
        .into_iter()
        .map(|[a, b]| [b, a])
        .collect();
    assert_eq!(ab, ba, "the operand order");
    ab
}

/// A patch with a curved side that overlaps the extent with width lies in the plane over its
/// whole extent, so the two share every place inside both faces (PF686, the pin's
/// `coincide::boundary`): the answer names a point of each side that bounds the region, the
/// patch's bulged side (`v = 0`, inside the extent from `y = 0.5` to 1) and the extent's
/// side `y = 1` (across the patch from `x = -0.5` to 0.5), each within the slack. Before PF686 it was refused: its
/// overlap is no polygon.
#[test]
fn a_curved_patch_that_overlaps_shares_the_region_in_both_faces() {
    let bulged = in_plane(
        &[
            [[-0.5, 1.0], [-0.5, 2.0]],
            [[0.0, 0.0], [0.0, 2.0]],
            [[0.5, 1.0], [0.5, 2.0]],
        ],
        None,
    );
    let fe = rect(-1.0, -1.0, 1.0, 1.0);
    let at = beside_region(&bulged, fe);
    let (patch, ne) = &bulged;
    let plane = flat([0.0; 3]);
    let on_side = |q: Point2, e: &Extent2d| {
        [
            q.x - e.x_min(),
            e.x_max() - q.x,
            q.y - e.y_min(),
            e.y_max() - q.y,
        ]
        .iter()
        .any(|d| d.abs() <= 2.0 * zone().mm())
    };
    for &[on_plane, on_patch] in &at {
        assert!(fe.contains_point(on_plane, 1e-12) && ne.contains_point(on_patch, 1e-12));
        assert!(
            dist(plane.point(on_plane), patch.point(on_patch)) <= ACC,
            "{at:?}"
        );
        assert!(on_side(on_plane, &fe) || on_side(on_patch, ne), "{at:?}");
    }
    // The bulged side, at its middle sample, and the extent's side `y = 1` inside the patch
    // (within the slack of it, where a lattice line leaves the extent).
    let bulge = at
        .iter()
        .any(|[p, q]| q.y == 0.0 && (p.y - 0.5).abs() <= 1e-9);
    let top = at
        .iter()
        .any(|[p, _]| (p.y - 1.0).abs() <= 2.0 * zone().mm() && p.x.abs() < 0.5);
    assert!(bulge && top, "{at:?}");
}

/// The same patch clear of the extent by 0.3, where the hull of its control points still
/// reaches into it: the two share no point, and that is the answer. The patch lies in the
/// plane, its bulged side's zeros all off the extent: refused for them until row `PF7444`.
#[test]
fn a_curved_patch_clear_of_an_extent_its_hull_reaches_shares_nothing() {
    let bulged = in_plane(
        &[
            [[-0.5, 1.0], [-0.5, 2.0]],
            [[0.0, 0.0], [0.0, 2.0]],
            [[0.5, 1.0], [0.5, 2.0]],
        ],
        None,
    );
    let plane = (flat([0.0; 3]), rect(-1.0, -1.0, 1.0, 0.2));
    for pair in [
        [plane.clone(), bulged.clone()],
        [bulged.clone(), plane.clone()],
    ] {
        let t = trace(&pair, &mut Budget::unlimited()).unwrap_or_else(|e| panic!("{e:?}"));
        assert!(t.branches.is_empty() && t.touches.is_empty(), "{t:?}");
        assert!(t.coincident.is_empty(), "{t:?}");
    }
}

// --- the rim ----------------------------------------------------------------------------

/// A plane through the edge `u = 0` of a NURBS plane: the curve runs along the rim, where
/// the grid's signs cannot see it, and is answered as that edge (research 73 §34): one
/// branch from the corner `(0, 0)` to `(0, 2)`, every point on the wall within the
/// tolerance. The same plane a little inside crosses the patch and is traced. (Before `SM6e`
/// this pair was refused, research 73 §19; the refusal is replaced on purpose.)
#[test]
fn a_curve_along_the_rim_is_answered_as_the_edge() {
    let wall = |x: f64| {
        Surface::Plane(Plane::new(frame(
            [x, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        )))
    };
    let be = rect(0.0, 0.0, 2.0, 2.0);
    let we = rect(-1.0, -1.0, 3.0, 3.0);
    let on = [(wall(0.0), we), nurbs(&flat([0.0; 3]), be)];
    let t = trace(&on, &mut Budget::unlimited()).unwrap();
    assert_eq!(t.branches.len(), 1, "{t:?}");
    let pts: Vec<Point3> = t.branches[0]
        .curve
        .points()
        .iter()
        .map(|&p| p3(p))
        .collect();
    assert!(
        pts.iter().all(|p| p.x.abs() <= ACC && p.z.abs() <= ACC),
        "{pts:?}"
    );
    let ys: Vec<f64> = pts.iter().map(|p| p.y).collect();
    let (lo, hi) = ys
        .iter()
        .fold((f64::MAX, f64::MIN), |(a, b), &y| (a.min(y), b.max(y)));
    assert!(lo.abs() <= ACC && (hi - 2.0).abs() <= ACC, "{lo} {hi}");
    let inside = [(wall(1e-3), we), nurbs(&flat([0.0; 3]), be)];
    let t = trace(&inside, &mut Budget::unlimited()).unwrap();
    assert_eq!(t.branches.len(), 1, "{t:?}");
}

/// Row `PF7444`: a NURBS patch leaves a cylinder of radius 10 inward from its own edge
/// `u = 0`, which stands on the cylinder at the angle 0.15 but for a third of [`ACC`] at its
/// middle, as a fitted rail does between two of its nodes: its field within the coincidence, and
/// too far off over the slope there to be answered as the edge. A face of the cylinder that starts at 0.2, some half a millimetre
/// from that edge, stands at least 0.05 over the patch and meets nothing, though their boxes
/// overlap and the patch's plane cuts the face past the patch's far side, at 0.51: the pair was
/// refused for the edge. A face that holds the edge is answered with
/// curves on it (row `PF7189`) or refused: splitting past a rim off the other face must not lose one that is on it.
#[test]
fn a_rim_off_the_other_face_does_not_refuse_the_pair() {
    let (c, s) = (fmath::cos(0.15), fmath::sin(0.15));
    // the middle quartic Bernstein term alone, `6 t^2 (1 - t)^2`: 3/8 of this at its middle
    let off = [0.0, 0.0, 0.9 * ACC, 0.0, 0.0];
    let on = |k: usize| 20.0 * f64::from(u8::try_from(k).unwrap()) / 4.0;
    let edge = (0..5).map(|k| {
        let r = 10.0 - off[k];
        [r * c, r * s, on(k)]
    });
    let far = (0..5).map(|k| [8.85, 4.53, on(k)]);
    let n = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(4, [[0.0; 5], [1.0; 5]].concat()).unwrap(),
        PointNet::new(2, 5, edge.chain(far).collect()).unwrap(),
        None,
    )
    .unwrap();
    let patch = (Surface::Nurbs(Arc::new(n)), rect(0.0, 0.0, 1.0, 1.0));
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let tube = Surface::Cylinder(Cylinder::new(f, mm(10.0), Sense::Forward).unwrap());
    let face = |u0: f64, u1: f64| (tube.clone(), rect(10.0 * u0, -1.0, 10.0 * u1, 21.0));
    for pair in [
        [face(0.2, 0.9), patch.clone()],
        [patch.clone(), face(0.2, 0.9)],
    ] {
        let t = trace(&pair, &mut Budget::unlimited()).unwrap_or_else(|e| panic!("{e:?}"));
        assert!(t.branches.is_empty() && t.touches.is_empty(), "{t:?}");
        assert!(t.coincident.is_empty(), "{t:?}");
    }
    // the edge on the face: answered or refused, whichever surface is first and in both modes
    for pair in [[face(0.1, 0.9), patch.clone()], [patch, face(0.1, 0.9)]] {
        let r = trace(&pair, &mut Budget::unlimited());
        // the curves answered cover the edge's two ends alone, 1.25 of its 20 each, with the split
        // and without it: what is asked here is that the edge is not lost
        match &r {
            Ok(t) => {
                for z in [0.0, 20.0] {
                    let end = Point3::new(10.0 * c, 10.0 * s, z);
                    let there = t.branches.iter().any(|b| {
                        let k = b.curve.knots();
                        [(k[0], Approach::Above), (k[k.len() - 1], Approach::Below)]
                            .into_iter()
                            .any(|(u, side)| {
                                (p3(b.curve.point(u, side).unwrap()) - end).length() < 100.0 * ACC
                            })
                    });
                    assert!(there, "no curve ends at the edge's end {z}: {t:?}");
                }
            }
            Err(e) => assert!(matches!(e, SsiError::Unresolved { .. }), "{e:?}"),
        }
        let [(a, ae), (b, be)] = &pair;
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        let r = intersect_sampled(a, ae, b, be, acc(), res(), zone(), budget, &stop);
        // the sampled readings may follow the edge, never answer that nothing is there
        assert!(
            r.as_ref().map_or(true, |(t, _)| !t.branches.is_empty()),
            "{r:?}"
        );
    }
}

/// A wall through the corner `(0, 0)` of a NURBS plane at a small angle to its edge
/// `u = 0`: the curve leaves the rim by a few tolerances at the far end, so it is not the
/// edge. Whatever squares near the corner answer as the rim, the result is never the
/// edge alone and never empty: one branch on the wall, or a refusal.
#[test]
fn a_wall_at_a_small_angle_to_the_rim_is_not_answered_as_the_edge() {
    let be = rect(0.0, 0.0, 2.0, 2.0);
    let we = rect(-1.0, -1.0, 3.0, 3.0);
    // The wall is `x = a y`: four tolerances off the edge at `y = 2`.
    let a = 2.0 * ACC;
    let wall = Surface::Plane(Plane::new(frame([0.0; 3], [1.0, -a, 0.0], [a, 1.0, 0.0])));
    let pair = [(wall, we), nurbs(&flat([0.0; 3]), be)];
    match trace(&pair, &mut Budget::unlimited()) {
        Err(SsiError::Unresolved { .. }) => {}
        Ok(t) => {
            assert_eq!(t.branches.len(), 1, "{t:?}");
            let pts: Vec<Point3> = t.branches[0]
                .curve
                .points()
                .iter()
                .map(|&p| p3(p))
                .collect();
            assert!(pts.iter().all(|p| (p.x - a * p.y).abs() <= ACC), "{pts:?}");
        }
        Err(other) => panic!("{other:?}"),
    }
}

// --- determinism ------------------------------------------------------------------------

/// Two runs give the same bits; the budget the first used gives them again, and one less
/// is exhausted, not a different answer.
#[test]
fn the_field_answer_is_the_same_bits_under_any_budget_that_suffices() {
    let cases = cases();
    for case in cases
        .iter()
        .filter(|c| c.name.starts_with("sphere vs nurbs plane"))
    {
        let mut b = Budget::unlimited();
        let first = trace(&case.pair, &mut b).unwrap();
        let used = b.used();
        assert_eq!(trace(&case.pair, &mut Budget::unlimited()).unwrap(), first);
        assert_eq!(trace(&case.pair, &mut Budget::new(used)).unwrap(), first);
        let short = trace(&case.pair, &mut Budget::new(used - 1)).unwrap_err();
        assert!(
            matches!(short, SsiError::Budget(Exhausted { .. })),
            "{short:?}"
        );
    }
}

/// A plane through a NURBS torus's equators, which lie on knot lines: each circle is traced
/// once, by the piece on whichever side the grid's signs see it. Over the whole torus the
/// outer circle lies on the rims `v = 0` and `v = 1` (one seam, not marked periodic in the
/// NURBS form): it is answered as the rim once, its copy on the high side dropped (research
/// 73 §34), so the answer is the two circles. (Before `SM6e` the whole torus was refused.)
#[test]
fn a_curve_along_a_knot_line_is_traced_once() {
    let torus = Surface::Torus(
        Torus::new(
            frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(3.0),
            mm(1.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let plane = (flat([0.0; 3]), rect(-5.0, -5.0, 5.0, 5.0));
    for (v0, v1) in [(0.25, 0.75), (-0.25, 0.25), (0.3, 0.7), (-0.2, 0.3)] {
        let pair = [plane.clone(), nurbs(&torus, rect(0.0, v0, 1.0, v1))];
        let t = trace(&pair, &mut Budget::unlimited()).unwrap();
        assert_eq!(t.branches.len(), 1, "v in [{v0}, {v1}]: {t:?}");
    }
    let whole = [plane, nurbs(&torus, rect(0.0, 0.0, 1.0, 1.0))];
    let t = trace(&whole, &mut Budget::unlimited()).unwrap();
    let radii: Vec<f64> = t
        .branches
        .iter()
        .map(|b| {
            let p = p3(b.curve.points()[0]);
            fmath::hypot(p.x, p.y)
        })
        .collect();
    assert_eq!(radii.len(), 2, "{t:?}");
    assert!(radii.iter().any(|r| (r - 4.0).abs() <= ACC), "{radii:?}");
    assert!(radii.iter().any(|r| (r - 2.0).abs() <= ACC), "{radii:?}");
}

// --- critical cells ---------------------------------------------------------------------

/// A named pair and its touch point.
type TouchCase = (&'static str, [(Surface, Extent2d); 2], Point3);

/// The SM0 truths with one touch each, by the field path: an analytic sphere against a
/// NURBS sphere tangent outside it, a torus against a NURBS plane on its outer equator, and
/// a sphere against a NURBS plane at its pole.
fn touch_cases() -> Vec<TouchCase> {
    let z = |o: [f64; 3]| frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let mut out = Vec::new();

    let t = sphere_sphere([0.0; 3], 2.0, [3.75, 0.0, 0.0], 1.75).unwrap();
    let s1 = Surface::Sphere(Sphere::new(z([0.0; 3]), mm(2.0), Sense::Forward).unwrap());
    let s2 = Surface::Sphere(Sphere::new(z([3.75, 0.0, 0.0]), mm(1.75), Sense::Forward).unwrap());
    out.push((
        "spheres tangent",
        [
            (s1, rect(0.0, 0.0, 1.0, 1.0)),
            nurbs(&s2, rect(0.0, 0.0, 1.0, 1.0)),
        ],
        p3(t.touches[0]),
    ));

    let t = torus_plane_parallel(3.0, 1.0, 4.0).unwrap();
    let torus = Surface::Torus(Torus::new(z([0.0; 3]), mm(3.0), mm(1.0), Sense::Forward).unwrap());
    let plane = Surface::Plane(Plane::new(frame(
        [0.0, 4.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
    )));
    out.push((
        "torus on a plane",
        [
            (torus, rect(0.0, 0.0, 1.0, 1.0)),
            nurbs(&plane, rect(-5.0, -2.0, 5.0, 2.0)),
        ],
        p3(t.touches[0]),
    ));

    let t = tiny_loop(3.0, 0.0).unwrap();
    let sphere = Surface::Sphere(Sphere::new(z([0.0; 3]), mm(3.0), Sense::Forward).unwrap());
    let top = Surface::Plane(Plane::new(z([0.0, 0.0, 3.0])));
    out.push((
        "sphere on a plane",
        [
            (sphere, rect(0.0, 0.0, 1.0, 1.0)),
            nurbs(&top, rect(-2.0, -2.0, 2.5, 2.5)),
        ],
        p3(t.touches[0]),
    ));
    out
}

/// Each touch truth is one touch within the accuracy of the truth's point, its uv on both
/// sides on it, with no branch; either order of the operands gives the same point.
#[test]
fn the_field_path_answers_the_sm0_touches() {
    for (name, pair, at) in touch_cases() {
        let [(a, ae), (b, be)] = &pair;
        for swapped in [false, true] {
            let t = if swapped {
                intersect(
                    b,
                    be,
                    a,
                    ae,
                    acc(),
                    res(),
                    zone(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
            } else {
                trace(&pair, &mut Budget::unlimited())
            }
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
            assert!(t.branches.is_empty() && t.nodes.is_empty(), "{name}: {t:?}");
            assert_eq!(t.touches.len(), 1, "{name}: {:?}", t.touches);
            let touch = &t.touches[0];
            assert!(dist(touch.point, at) <= ACC, "{name}: {:?}", touch.point);
            let sides = if swapped { [b, a] } else { [a, b] };
            for (s, uv) in sides.iter().zip(touch.uv) {
                assert!(dist(s.point(uv), touch.point) <= ACC, "{name}");
            }
        }
    }
}

/// Spheres a gap apart: within the coincidence a touch at the gap, past it nothing.
#[test]
fn a_gap_within_the_coincidence_is_a_touch_and_past_it_nothing() {
    let z = |o: [f64; 3]| frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    for (gap, touches) in [(1e-7, 1), (1e-5, 0)] {
        let s1 = Surface::Sphere(Sphere::new(z([0.0; 3]), mm(2.0), Sense::Forward).unwrap());
        let c = 3.75 + gap;
        let s2 = Surface::Sphere(Sphere::new(z([c, 0.0, 0.0]), mm(1.75), Sense::Forward).unwrap());
        let pair = [
            (s1, rect(0.0, 0.0, 1.0, 1.0)),
            nurbs(&s2, rect(0.0, 0.0, 1.0, 1.0)),
        ];
        let t = trace(&pair, &mut Budget::unlimited()).unwrap_or_else(|e| panic!("{gap}: {e:?}"));
        assert!(t.branches.is_empty(), "{gap}");
        assert_eq!(t.touches.len(), touches, "{gap}: {:?}", t.touches);
        if let Some(p) = t.touches.first() {
            assert!(
                dist(p.point, Point3::new(2.0, 0.0, 0.0)) <= ACC,
                "{gap}: {:?}",
                p.point
            );
        }
    }
}

/// A loop wider than the accuracy where the surfaces run within the coincidence: a sphere
/// against a NURBS plane cutting a cap `1.6e-9` deep, a circle about `9.8e-5` across. Its
/// lens is no deeper than the coincidence, so it is a touch at the cap's middle, as the
/// closed forms answer it (04 11-30, SS4 thin lens); the same cap twice as deep as the
/// coincidence is a loop, traced.
#[test]
fn a_loop_within_the_coincidence_is_a_touch_and_one_past_it_is_traced() {
    let z = |o: [f64; 3]| frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let tol = zone().mm();
    for delta in [1.6e-9, 2.0 * tol] {
        let t = tiny_loop(3.0, delta).unwrap();
        let sphere = Surface::Sphere(Sphere::new(z([0.0; 3]), mm(3.0), Sense::Forward).unwrap());
        let top = Surface::Plane(Plane::new(z([0.0, 0.0, 3.0 - delta])));
        let case = truth_case(
            "tiny loop",
            [
                (sphere, rect(0.0, 0.0, 1.0, 1.0)),
                nurbs(&top, rect(-2.0, -2.0, 2.5, 2.5)),
            ],
            &t,
            |_| true,
            |p| p,
        );
        let traced =
            trace(&case.pair, &mut Budget::unlimited()).unwrap_or_else(|e| panic!("{e:?}"));
        if delta < tol {
            assert!(traced.branches.is_empty(), "{delta}: {traced:?}");
            assert_eq!(traced.touches.len(), 1, "{delta}: {traced:?}");
            let at = traced.touches.first().map(|t| t.point).unwrap();
            assert!(dist(at, p3([0.0, 0.0, 3.0])) <= tol, "{delta}: {at:?}");
        } else {
            assert_eq!(traced.branches.len(), 1, "{delta}: {traced:?}");
            holds(&case, &traced);
        }
    }
}

/// The loop above, `1.6e-9` deep, with a proved crossing of the plane face's rim on it
/// (row PF3434, [`crate::general::intersect_crossing`]): a Boolean's edge stage proved the
/// face's boundary crosses the sphere there, so the loop crosses that boundary and is no one
/// point; it is traced, as the deeper loop is, and holds the truth. Without the crossing it is
/// the touch above; with a crossing away from it (off the loop's box) it stays the touch.
#[test]
fn a_shallow_loop_through_a_proved_rim_crossing_is_traced() {
    let z = |o: [f64; 3]| frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let delta = 1.6e-9;
    let t = tiny_loop(3.0, delta).unwrap();
    let sphere = Surface::Sphere(Sphere::new(z([0.0; 3]), mm(3.0), Sense::Forward).unwrap());
    let top = Surface::Plane(Plane::new(z([0.0, 0.0, 3.0 - delta])));
    let case = truth_case(
        "tiny loop",
        [
            (sphere, rect(0.0, 0.0, 1.0, 1.0)),
            nurbs(&top, rect(-2.0, -2.0, 2.5, 2.5)),
        ],
        &t,
        |_| true,
        |p| p,
    );
    // the loop's radius, in the plane's uv (its x and y)
    let r = (2.0 * 3.0 * delta - delta * delta).sqrt();
    let ask = |at: Point2| {
        let [(a, ae), (b, be)] = &case.pair;
        let crossing = [crate::general::RimCrossing::Through {
            side: 1,
            uv: at,
            parted: false,
        }];
        crate::general::intersect_crossing(
            a,
            ae,
            b,
            be,
            acc(),
            [Length::ZERO; 2],
            &crossing,
            res(),
            zone(),
            false,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{e:?}"))
    };
    let (traced, owed) = ask(Point2::new(r, 0.0));
    assert!(owed.is_none(), "{owed:?}");
    assert_eq!(traced.branches.len(), 1, "{traced:?}");
    assert!(traced.touches.is_empty(), "{traced:?}");
    // The surfaces meet at a grazing angle (about 3e-5 rad at the loop), so the curve is
    // placed within its certificate's 1.3e-6, a little past the coincidence: the trace states
    // what it proves, and the curve is held within that.
    holds_with(&case, &traced, 2.0 * zone().mm());
    let (traced, _) = ask(Point2::new(1.0, 1.0));
    assert!(traced.branches.is_empty(), "{traced:?}");
    assert_eq!(traced.touches.len(), 1, "{traced:?}");
}

/// The pair of `case` traced, told that two rims cross at the points `nodes`.
fn told(case: &Case, nodes: &[Point3]) -> Traced {
    let [(a, ae), (b, be)] = &case.pair;
    let crossings: Vec<_> = nodes
        .iter()
        .map(|&at| crate::general::RimCrossing::Node { at })
        .collect();
    let (traced, owed) = crate::general::intersect_crossing(
        a,
        ae,
        b,
        be,
        acc(),
        [Length::ZERO; 2],
        &crossings,
        res(),
        zone(),
        false,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{}: {e:?}", case.name));
    assert!(owed.is_none(), "{}: {owed:?}", case.name);
    traced
}

/// A stated node changes nothing where the surfaces do not touch, crossing, at the point
/// (row PF6586): a point of a section where they cross at an angle, one off both surfaces, and
/// one half a millimetre along a curve from the pair's true node.
#[test]
fn a_node_that_is_none_leaves_the_answer_as_it_is() {
    for (case, node) in node_cases() {
        let plain = told(&case, &[]);
        let on = plain
            .branches
            .iter()
            .map(|b| {
                p3(b.curve
                    .point(b.curve.domain().mid(), Approach::Above)
                    .unwrap())
            })
            .find(|p| dist(*p, node) > 0.5);
        let on = on.unwrap_or_else(|| panic!("{}: no point off the node", case.name));
        for at in [on, node + (on - node) * 3.0, node + (on - node) * 0.5] {
            assert_eq!(told(&case, &[at]), plain, "{}: {at:?}", case.name);
        }
    }
}

// --- nodes ------------------------------------------------------------------------------

/// The SM0 figure eights, each with its node: Viviani's curve (an analytic sphere and a
/// NURBS cylinder tangent to it at the node; the curve passes through the sphere's poles
/// too) and the torus's spiric figure eight (a plane at `big - small` from its axis and a
/// NURBS torus).
fn node_cases() -> Vec<(Case, Point3)> {
    let mut out = Vec::new();
    let t = viviani(1.0).unwrap();
    // Seams away from the node at (2, 0, 0).
    let sphere = Surface::Sphere(
        Sphere::new(
            frame([0.0; 3], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]),
            mm(2.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let cyl = Surface::Cylinder(
        Cylinder::new(
            frame([1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [-1.0, 0.0, 0.0]),
            mm(1.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    out.push((
        truth_case(
            "viviani",
            [
                (sphere, rect(0.0, 0.0, 1.0, 1.0)),
                nurbs(&cyl, rect(0.0, -2.5, TAU, 2.5)),
            ],
            &t,
            |_| true,
            |p| p,
        ),
        p3(t.nodes[0].point),
    ));
    let t = torus_plane_parallel(3.0, 1.0, 2.0).unwrap();
    let torus = Surface::Torus(
        Torus::new(
            frame([0.0; 3], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]),
            mm(3.0),
            mm(1.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let plane = Surface::Plane(Plane::new(frame(
        [0.0, 2.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
    )));
    out.push((
        truth_case(
            "torus figure eight",
            [
                (plane, rect(-5.0, -2.0, 5.0, 2.0)),
                nurbs(&torus, rect(0.0, 0.0, 1.0, 1.0)),
            ],
            &t,
            |_| true,
            |p| p,
        ),
        p3(t.nodes[0].point),
    ));
    // The same with the node inside a piece: the torus turned so that the node is at
    // `u = 0.6`, and cut to `v` in [0.15, 0.9] so that its arcs are not split at the inner
    // equator.
    let (c, s) = fmath::sin_cos(0.6 * TAU);
    let torus = Surface::Torus(
        Torus::new(
            frame([0.0; 3], [0.0, 0.0, 1.0], [c, s, 0.0]),
            mm(3.0),
            mm(1.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let plane = Surface::Plane(Plane::new(frame(
        [0.0, 2.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
    )));
    let tube = |p: Point3| {
        let a = fmath::atan2(p.z, fmath::hypot(p.x, p.y) - 3.0) / TAU;
        a.rem_euclid(1.0)
    };
    // The NURBS form's `v` is not the tube's angle (its rational quarter arcs run unevenly:
    // `v = 0.15` is the angle 0.1513 turns), so the cut is read on the surface itself.
    let cut = nurbs(&torus, rect(0.0, 0.15, 1.0, 0.9));
    let [lo, hi] = [0.15, 0.9].map(|v| tube(cut.0.point(Point2::new(0.5, v))));
    out.push((
        truth_case(
            "torus figure eight, node inside a piece",
            [(plane, rect(-5.0, -2.0, 5.0, 2.0)), cut],
            &t,
            |p| (lo..=hi).contains(&tube(p)),
            |p| p,
        ),
        p3(t.nodes[0].point),
    ));
    out
}

/// A figure eight is traced with a crossing node at its node, the branches meeting there
/// and holding to the truth as any branch does. Both of the torus's figure eights (row
/// PF1102: the node's square is a proved crossing touch) and Viviani's (row PF2043: before
/// it, `g`'s rounding, fixed while its signal near the node shrinks as the square of the
/// distance, left the saddle squares within the rounding wider than the coincidence and the
/// node was refused, 73 §26; the band squares' field is now made about each, its rounding of
/// their size). A span that ends at a node keeps the node's bound (the
/// march's certifier concedes such a span its distance to the node once it is within 256
/// coincidences, `certify.rs` `near`: no Krawczyk test runs at a node), so the
/// certificates may reach that far; the curve itself is held on both closed-form surfaces
/// within the accuracy (the torus's: 1.04e-7 at worst, away from the node). Viviani's node
/// squares, read on fields remade within their exact band, lie within the reach of the
/// proved crossing tangency at `(2, 0, 0)`, so its branch count is proved: nothing is owed.
#[test]
fn the_field_path_answers_the_sm0_nodes() {
    let near = 256.0 * zone().mm();
    for (case, at) in node_cases() {
        let t = match trace(&case.pair, &mut Budget::unlimited()) {
            Ok(t) => t,
            Err(e) => panic!("{}: {e:?}", case.name),
        };
        assert_eq!(t.owed, None, "{}", case.name);
        let crossings: Vec<_> = t
            .nodes
            .iter()
            .filter(|n| matches!(n.kind, NodeKind::Crossing))
            .collect();
        assert_eq!(crossings.len(), 1, "{}: {:?}", case.name, t.nodes);
        assert!(
            dist(crossings[0].point, at) <= ACC,
            "{}: {:?}",
            case.name,
            crossings[0].point
        );
        holds_with(&case, &t, near);
    }
}

/// A plane touching a torus's outside where its box's seam rim runs (`u = 0`, `v = 0`)
/// or at `u = 1/4` on the rim `v = 0`: the touch is certified as one isolated point at
/// the truth, in both operand orders and at two resolutions, with no branch. Before
/// `SM9c` the corner square stalled along the rim (73 §32): the critical test ran after the
/// rim check, and a rim edge strictly signed but within the coincidence was taken for a
/// curve along it.
#[test]
fn a_touch_on_a_seam_rim_is_certified() {
    let z = |o: [f64; 3]| frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    for (big, small) in [(3.0, 1.0), (5.0, 1.5)] {
        let d = big + small;
        let torus =
            Surface::Torus(Torus::new(z([0.0; 3]), mm(big), mm(small), Sense::Forward).unwrap());
        let planes = [
            (
                Surface::Plane(Plane::new(frame(
                    [0.0, d, 0.0],
                    [0.0, 1.0, 0.0],
                    [1.0, 0.0, 0.0],
                ))),
                Point3::new(0.0, d, 0.0),
            ),
            (
                Surface::Plane(Plane::new(frame(
                    [d, 0.0, 0.0],
                    [1.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                ))),
                Point3::new(d, 0.0, 0.0),
            ),
        ];
        let pe = rect(-3.0, -3.0, 3.0, 3.0);
        let te = rect(0.0, 0.0, 1.0, 1.0);
        for (plane, at) in planes {
            for r in [1e-9, 1e-5] {
                let res = Resolution::new(mm(r)).unwrap();
                let a = Accuracy::new(mm(ACC)).unwrap();
                let zone = scx_num::units::coincident(res, a, a);
                for swapped in [false, true] {
                    let ((s0, e0), (s1, e1)) = if swapped {
                        ((&plane, &pe), (&torus, &te))
                    } else {
                        ((&torus, &te), (&plane, &pe))
                    };
                    let t = intersect(
                        s0,
                        e0,
                        s1,
                        e1,
                        [a, a],
                        res,
                        zone,
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap_or_else(|e| panic!("{big} {at:?} res {r} swapped {swapped}: {e:?}"));
                    let case = format!("{big} {at:?} res {r} swapped {swapped}");
                    assert!(
                        t.branches.is_empty(),
                        "{case}: {} branches",
                        t.branches.len()
                    );
                    assert_eq!(t.touches.len(), 1, "{case}: {:?}", t.touches);
                    assert!(
                        dist(t.touches[0].point, at) <= ACC,
                        "{case}: {:?}",
                        t.touches
                    );
                }
            }
        }
    }
}

/// `MR1f` (74 §85.2): a near-tangent pair moved a million away certifies as tightly as in
/// place, its curves moved by the same offset. Before the local frame the grazing pair's
/// bound grew from 3.2e-6 to 3.2e-5 and the equal pair's from 2.5e-6 to 3.4e-4, past
/// `Resolution::approx` (5e-6), and both were refused `Uncertified` far out.
#[test]
fn a_far_pair_certifies_as_in_place() {
    let res = Resolution::new(mm(1e-5)).unwrap();
    let off = 1.0e6;
    for (ra, rb, zc) in [(5.0, 5.0, 9.99), (3.5, 3.5, 2e-4)] {
        let run = |o: f64| {
            let a = Surface::Cylinder(
                Cylinder::new(
                    frame([o - 15.0, -o, o], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
                    mm(ra),
                    Sense::Forward,
                )
                .unwrap(),
            );
            let b = Surface::Cylinder(
                Cylinder::new(
                    frame([o, -o - 15.0, o + zc], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]),
                    mm(rb),
                    Sense::Forward,
                )
                .unwrap(),
            );
            let (ea, eb) = (
                rect(0.0, 0.0, TAU * ra, 30.0),
                rect(0.0, 0.0, TAU * rb, 30.0),
            );
            let mut budget = Budget::unlimited();
            intersect(
                &a,
                &ea,
                &b,
                &eb,
                [Accuracy::ZERO; 2],
                res,
                res.approx(),
                &mut budget,
                &Stop::new(),
            )
            .unwrap()
        };
        let (here, far) = (run(0.0), run(off));
        assert!(!here.branches.is_empty());
        assert_eq!(here.branches.len(), far.branches.len());
        for (h, f) in here.branches.iter().zip(&far.branches) {
            let (bh, bf) = (
                h.certificate.curve.to_surfaces().mm(),
                f.certificate.curve.to_surfaces().mm(),
            );
            assert!(bf <= res.approx().mm(), "far bound {bf:e}");
            assert!(bf <= 1.05 * bh, "far bound {bf:e} against {bh:e} in place");
            let d = h.curve.domain();
            for k in 0..=8 {
                let t = d.min() + d.length() * f64::from(k) / 8.0;
                let ph = Point3::from(h.curve.point(t, Approach::Above).unwrap());
                let pf = Point3::from(f.curve.point(t, Approach::Above).unwrap());
                let moved = Point3::new(pf.x - off, pf.y + off, pf.z - off);
                assert!(moved.distance(ph) <= bh + bf, "{moved:?} against {ph:?}");
            }
        }
    }
}

/// `MR1f` (74 §85.3): two crossed cylinders overlapping by `5e-6`, under the coincidence, meet
/// in one touch at the lens's deepest point wherever they are turned or placed. Turned, the
/// pieces' world boxes took in the narrow cylinder's axis, where its gradient vanishes, so
/// the lens's depth proof had no coincidence bound and the loop stayed traced (bench
/// `crossed-cylinders-a-hair-deep-united`, turned, mirrored and far).
#[test]
fn a_turned_hair_deep_crossing_is_one_touch() {
    let res = Resolution::new(mm(1e-5)).unwrap();
    let a = Surface::Cylinder(
        Cylinder::new(
            frame([-13.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            mm(2.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let b = Surface::Cylinder(
        Cylinder::new(
            frame([0.0, -13.0, 7.499_995], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
            mm(5.5),
            Sense::Forward,
        )
        .unwrap(),
    );
    let (ea, eb) = (
        rect(0.0, 0.0, TAU * 2.0, 26.0),
        rect(0.0, 0.0, TAU * 5.5, 26.0),
    );
    let turn =
        Affine::rotation(Point3::new(1.0, -2.0, 3.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let away = Affine::translation(Vec3::new(1.0e6, -1.0e6, 1.0e6));
    for maps in [vec![], vec![turn], vec![turn, away]] {
        let place = |s: &Surface| {
            maps.iter()
                .fold(s.clone(), |s, m| s.transformed(m).unwrap().0)
        };
        let (sa, sb) = (place(&a), place(&b));
        let mut budget = Budget::unlimited();
        let t = intersect(
            &sa,
            &ea,
            &sb,
            &eb,
            [Accuracy::ZERO; 2],
            res,
            res.approx(),
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        assert!(t.branches.is_empty(), "{} branches", t.branches.len());
        assert_eq!(t.touches.len(), 1);
        let want = maps
            .iter()
            .fold(Point3::new(0.0, 0.0, 2.0 - 2.5e-6), |p, m| m.apply(p));
        let got = t.touches.first().unwrap().point;
        assert!(
            got.distance(want) <= res.zone().mm(),
            "{got:?} against {want:?}"
        );
    }
}

/// `MR1p` (research 74, seam loops): a plane `4e-11` inside a torus's outer equator cuts a real
/// loop about `3e-5` across, below the coincidence, so the pair is one touch at the
/// equator's point. Where the torus's seams pass through that point they cut the loop into
/// two or four chains, which the lens proof joins across the seams; the answer is the same
/// as where no seam cuts it, in place and turned a million out.
#[test]
fn a_shallow_loop_cut_by_the_seams_is_one_touch() {
    let res = Resolution::new(mm(1e-5)).unwrap();
    let plane = Surface::Plane(Plane::new(frame(
        [13.0 - 4e-11, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    )));
    let pe = rect(-13.0, -1.0, 13.0, 1.0);
    let torus = |x: [f64; 3]| {
        Surface::Torus(
            Torus::new(
                frame([0.0; 3], [0.0, 0.0, 1.0], x),
                mm(10.0),
                mm(3.0),
                Sense::Forward,
            )
            .unwrap(),
        )
    };
    // Both seams through the touch, `u`'s only, and neither.
    let cases = [
        (torus([1.0, 0.0, 0.0]), rect(0.0, 0.0, 1.0, 1.0)),
        (torus([1.0, 0.0, 0.0]), rect(0.0, -0.5, 1.0, 0.5)),
        (torus([0.0, 1.0, 0.0]), rect(0.0, -0.5, 1.0, 0.5)),
    ];
    let turn =
        Affine::rotation(Point3::new(1.0, -2.0, 3.0), Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let away = Affine::translation(Vec3::new(1.0e6, -1.0e6, 1.0e6));
    for (k, (t, te)) in cases.iter().enumerate() {
        for maps in [vec![], vec![turn, away]] {
            let place = |s: &Surface| {
                maps.iter()
                    .fold(s.clone(), |s, m| s.transformed(m).unwrap().0)
            };
            let (st, sp) = (place(t), place(&plane));
            let got = intersect(
                &st,
                te,
                &sp,
                &pe,
                [Accuracy::ZERO; 2],
                res,
                res.approx(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("case {k}, {} maps: {e:?}", maps.len()));
            assert!(
                got.branches.is_empty(),
                "case {k}: {} branches",
                got.branches.len()
            );
            assert_eq!(got.touches.len(), 1, "case {k}");
            let want = maps
                .iter()
                .fold(Point3::new(13.0, 0.0, 0.0), |p, m| m.apply(p));
            let at = got.touches.first().unwrap().point;
            assert!(
                at.distance(want) <= res.zone().mm(),
                "case {k}: {at:?} against {want:?}"
            );
        }
    }
}

// --- cuts at the field side's rim --------------------------------------------------------

/// A round of radius 30 on a 100 block's edge, from its crest (`y` 30, `z` 100) down to the
/// side `y` 0, over `x` in `along`, and the radius 25 hole down through it with its axis at
/// `x` 50, `y`.
fn round_and_hole(y: f64, along: [f64; 2]) -> [(Surface, Extent2d); 2] {
    let round = Cylinder::new(
        frame([0.0, 30.0, 70.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        mm(30.0),
        Sense::Forward,
    )
    .unwrap();
    let hole = Cylinder::new(
        frame([50.0, y, -5.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(25.0),
        Sense::Forward,
    )
    .unwrap();
    let [x0, x1] = along;
    [
        (
            Surface::Cylinder(round),
            rect(30.0 * FRAC_PI_2, x0, 60.0 * FRAC_PI_2, x1),
        ),
        (Surface::Cylinder(hole), rect(0.0, 0.0, TAU * 25.0, 110.0)),
    ]
}

/// The one branch of [`round_and_hole`] runs between the crest's points `half` either side of
/// `x` 50. Its ends lie on both surfaces and on the crest, and at every knot its tangent is
/// the surfaces' own: no span is bent by an end off the curve.
fn cut_on_the_crest(y: f64, half: f64, along: [f64; 2]) {
    let pair = round_and_hole(y, along);
    let t = trace(&pair, &mut Budget::unlimited()).unwrap();
    assert_eq!(t.branches.len(), 1, "y {y}");
    let b = &t.branches[0];
    let d = b.curve.domain();
    let mut ends = [d.min(), d.max()].map(|s| p3(b.curve.point(s, Approach::Above).unwrap()));
    ends.sort_by(|p, q| p.x.total_cmp(&q.x));
    for (p, x) in ends.into_iter().zip([50.0 - half, 50.0 + half]) {
        assert!(dist(p, p3([x, 30.0, 100.0])) < 1e-10, "y {y}: {p:?}");
        assert!((p.z - 100.0).abs() < 1e-13, "y {y}: {p:?}");
        let off = fmath::hypot(p.x - 50.0, p.y - y) - 25.0;
        assert!(off.abs() < 1e-13, "y {y}: {off:e}");
    }
    for &s in b.curve.knots() {
        let [p, c] = b.curve.derivs::<2>(s, Approach::Above).unwrap();
        let (p, [cx, cy, cz]) = (p3(p), c);
        let on_round = Vec3::new(0.0, p.y - 30.0, p.z - 70.0);
        let on_hole = Vec3::new(p.x - 50.0, p.y - y, 0.0);
        let way = on_round.cross(on_hole);
        let c = Vec3::new(cx, cy, cz);
        let turn = c.cross(way).length() / (c.length() * way.length());
        assert!(turn < 1e-6, "y {y} at {s}: {turn:e}");
    }
}

/// A branch cut at the field side's rim ends on the intersection, not on the chord that
/// crosses the rim (#24797). At `y` 45 the cut falls just past a vertex, and an end off the
/// round turns the tangent there.
#[test]
fn a_cut_at_the_rim_ends_on_both_surfaces() {
    cut_on_the_crest(45.0, 20.0, [0.0, 100.0]);
    cut_on_the_crest(40.0, 525_f64.sqrt(), [0.0, 100.0]);
}

/// The branch meets the rim at 1.6 degrees.
#[test]
fn a_cut_at_a_shallow_angle_to_the_rim_ends_on_both_surfaces() {
    cut_on_the_crest(54.99, 0.4999_f64.sqrt(), [0.0, 100.0]);
}

/// The branch leaves the field side's extent at its corners.
#[test]
fn a_cut_at_the_rims_corners_ends_on_both_surfaces() {
    cut_on_the_crest(45.0, 20.0, [30.0, 70.0]);
    cut_on_the_crest(45.0, 20.0, [30.0, 100.0]);
}

// --- a net's pole --------------------------------------------------------------------------

/// The circle a plane through the north pole of a NURBS sphere of radius 3 cuts, traced: the
/// plane's normal leans `lean` out of the equator's plane, toward `turn` radians from the seam.
/// On part of the net's pole side the curve runs to the pole and on the rest it does not.
fn through_the_pole(turn: f64, lean: f64) -> Case {
    let (sn, cs) = fmath::sin_cos(turn);
    let (up, flat) = fmath::sin_cos(lean);
    let n = Vec3::new(flat * cs, flat * sn, up);
    let pole = Point3::new(0.0, 0.0, 3.0);
    let sphere = Surface::Sphere(
        Sphere::new(
            frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(3.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let side = Vec3::new(-sn, cs, 0.0);
    let plane = Surface::Plane(Plane::new(Frame::new(pole, n, side).unwrap()));
    let (c, across) = (Point3::ORIGIN + n * (3.0 * up), n.cross(side));
    let r = 3.0 * flat;
    Case {
        name: "a plane through the pole",
        pair: [
            nurbs(&sphere, rect(0.0, 0.0, 1.0, 1.0)),
            (plane, rect(-7.0, -7.0, 7.0, 7.0)),
        ],
        surfs: [
            Surf::Sphere {
                centre: [0.0; 3],
                radius: 3.0,
            },
            Surf::Plane {
                point: [pole.x, pole.y, pole.z],
                normal: [n.x, n.y, n.z],
            },
        ],
        samples: (0..400)
            .map(|i| {
                let (s, k) = fmath::sin_cos(TAU * f64::from(i) / 400.0);
                c + side * (r * k) + across * (r * s)
            })
            .collect(),
    }
}

/// A plane through a net's pole: the whole circle is traced, and it passes through the pole.
#[test]
fn a_curve_through_a_nets_pole_is_traced_to_it() {
    for turn in [0.3, 1.0, 2.5, 4.0] {
        for lean in [0.0, 0.2, -0.7, 1.2] {
            let case = through_the_pole(turn, lean);
            let t = trace(&case.pair, &mut Budget::unlimited())
                .unwrap_or_else(|e| panic!("{turn} {lean}: {e:?}"));
            holds(&case, &t);
        }
    }
}

/// A hole 0.12 across against a quarter of a thin ring 1000 across (solidcore's #25120). The
/// ring's piece is 800 long, so the field's gradient bound over it is thousands of times the
/// bound beside the hole, and a square 0.01 from the hole could not be told from a zero of the
/// field. Each square is judged by its own box too.
#[test]
fn a_small_hole_is_traced_on_a_long_thin_ring() {
    let z = |o: [f64; 3]| frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let res = Resolution::new(mm(1e-5)).unwrap();
    let (big, tube, r) = (500.0, 0.45, 0.06);
    let ring = Surface::Torus(Torus::new(z([0.0; 3]), mm(big), mm(tube), Sense::Forward).unwrap());
    for degrees in [0.0_f64, 0.0125] {
        let a = degrees.to_radians();
        let c = [500.5 * fmath::cos(a), 500.5 * fmath::sin(a)];
        let hole =
            Surface::Cylinder(Cylinder::new(z([c[0], c[1], 0.0]), mm(r), Sense::Forward).unwrap());
        let t = intersect(
            &hole,
            &rect(0.25 * TAU * r, 0.0, 0.75 * TAU * r, 0.2375),
            &ring,
            &rect(0.0, -0.0015, 1.0, 0.5),
            [Accuracy::ZERO; 2],
            res,
            res.approx(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("{degrees}: {e:?}"));
        assert!(!t.branches.is_empty() && t.touches.is_empty() && t.nodes.is_empty());
        for b in &t.branches {
            let d = b.curve.domain();
            for k in 0..=16 {
                let s = d.min() + d.length() * f64::from(k) / 16.0;
                let p = Point3::from(b.curve.point(s, Approach::Above).unwrap());
                let off_hole = fmath::hypot(p.x - c[0], p.y - c[1]) - r;
                let off_ring = fmath::hypot(fmath::hypot(p.x, p.y) - big, p.z) - tube;
                assert!(
                    off_hole.abs() <= 1e-5 && off_ring.abs() <= 1e-5,
                    "{degrees}: {p:?}"
                );
            }
        }
    }
}

/// The plane `x = 17` through a torus at its major radius 7 (minor 3, centred at
/// `(10, 0, 7)`, axis `z`): the spiric section meets the top circle at `(17, 0, 10)` with
/// contact of order 4 (`z = 10 - y^4 / 1176`), and in the torus's parameters touches the
/// knot line of the top circle at a knot, a corner of four net pieces (row `PF1131`). The
/// surfaces cross there; across the top the section is one branch, through that point, on
/// both surfaces within its bound, whichever way the extent lies about the corner.
#[test]
fn a_plane_through_a_torus_at_its_major_radius_is_traced_across_the_top() {
    let tf = Frame::new(Point3::new(10.0, 0.0, 7.0), Vec3::Z, Vec3::X).unwrap();
    let t = Surface::Torus(Torus::new(tf, mm(7.0), mm(3.0), Sense::Forward).unwrap());
    let pf = Frame::new(Point3::new(17.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let pl = Surface::Plane(Plane::new(pf));
    let pe = Extent2d::from_bounds(-6.0, 0.0, 6.0, 15.0).unwrap();
    let top = Point3::new(17.0, 0.0, 10.0);
    assert!((t.point(Point2::new(0.0, 0.25)) - top).length() < 1e-12);
    let res = Resolution::new(mm(1e-6)).unwrap();
    for (u1, v1) in [(0.2, 0.25), (0.21, 0.25), (0.2, 0.26)] {
        let te = Extent2d::from_bounds(-0.2, 0.0, u1, v1 + 0.25).unwrap();
        let (mut b, stop) = (Budget::unlimited(), Stop::new());
        let r = intersect(
            &pl,
            &pe,
            &t,
            &te,
            [Accuracy::ZERO; 2],
            res,
            res.approx(),
            &mut b,
            &stop,
        );
        let traced = r.unwrap_or_else(|e| panic!("{u1} {v1}: {e:?}"));
        let [branch] = traced.branches.as_slice() else {
            panic!("{u1} {v1}: {} branches", traced.branches.len());
        };
        let bound = branch.certificate.curve.to_surfaces().mm();
        assert!(bound <= res.approx().mm(), "{bound}");
        let d = branch.curve.domain();
        let (lo, hi) = (d.min(), d.max());
        let mut nearest = f64::INFINITY;
        for k in 0..=400_u32 {
            let s = lo + (hi - lo) * f64::from(k) / 400.0;
            let p = p3(branch.curve.point(s, Approach::Above).unwrap());
            nearest = nearest.min((p - top).length());
            assert!((p.x - 17.0).abs() <= bound, "{p:?}");
            let q = p - tf.origin();
            let ring = fmath::hypot(q.x, q.y) - 7.0;
            assert!((fmath::hypot(ring, q.z) - 3.0).abs() <= bound, "{p:?}");
        }
        assert!(nearest < 1e-3, "{u1} {v1}: {nearest}");
    }
}

/// PF2112 (the pr28313 probe's tiny plane): a plane face 0.01 wide standing across a NURBS
/// plane 100 wide meets it along a segment 0.01 long, from `(37.13, 41.29, 0)` to
/// `(37.14, 41.29, 0)`. The field side is the small face: the net's one arc runs the whole
/// line `y = 41.29` across the net, both its ends far past the face's opposite sides, and
/// the dyadic tries along it, `100 / 64` apart, never met the face, so the answer was empty.
/// The bisection across those two sides finds the face; the segment is kept at its truth,
/// either order and with the large plane analytic and the small one NURBS too.
#[test]
fn a_face_far_narrower_than_the_nets_arc_keeps_its_segment() {
    let big = (
        Surface::Plane(Plane::new(frame(
            [0.0; 3],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
        ))),
        rect(0.0, 0.0, 100.0, 100.0),
    );
    let tiny = (
        Surface::Plane(Plane::new(frame(
            [37.13, 41.29, -0.005],
            [0.0, -1.0, 0.0],
            [1.0, 0.0, 0.0],
        ))),
        rect(0.0, 0.0, 0.01, 0.01),
    );
    let (a, b) = (p3([37.13, 41.29, 0.0]), p3([37.14, 41.29, 0.0]));
    let pairs = [
        [tiny.clone(), nurbs(&big.0, big.1)],
        [nurbs(&big.0, big.1), tiny.clone()],
        [big.clone(), nurbs(&tiny.0, tiny.1)],
        [nurbs(&tiny.0, tiny.1), big.clone()],
    ];
    for (k, pair) in pairs.iter().enumerate() {
        let t = trace(pair, &mut Budget::unlimited()).unwrap_or_else(|e| panic!("{k}: {e:?}"));
        let [br] = t.branches.as_slice() else {
            panic!("{k}: {} branches", t.branches.len());
        };
        assert!(t.nodes.is_empty() && t.touches.is_empty(), "{k}");
        let bound = br.certificate.curve.to_surfaces().mm().max(ACC);
        let d = br.curve.domain();
        let ends = [
            p3(br.curve.point(d.min(), Approach::Above).unwrap()),
            p3(br.curve.point(d.max(), Approach::Below).unwrap()),
        ];
        let fit = |x: Point3, y: Point3| dist(x, a) <= bound && dist(y, b) <= bound;
        assert!(
            fit(ends[0], ends[1]) || fit(ends[1], ends[0]),
            "{k}: {ends:?}"
        );
        for i in 0..=100_u32 {
            let s = d.min() + (d.max() - d.min()) * f64::from(i) / 100.0;
            let p = p3(br.curve.point(s, Approach::Above).unwrap());
            assert!(point_segment(p, a, b) <= bound, "{k}: {p:?}");
        }
    }
}

/// The unit sphere about the origin, whole, and the face of the plane `z = 0` over `x` in
/// `[x0, x1]`, `y` in `[-5, 5]`: the plane holds the sphere's equator, and the face the part
/// of it with `x >= x0` (pr28313's tan-out and tan-in at `x0 = 1` and `x1 = 1`).
fn equator_and_face(x0: f64, x1: f64) -> [(Surface, Extent2d); 2] {
    let z = [0.0, 0.0, 1.0];
    let k = Sphere::new(frame([0.0; 3], z, [1.0, 0.0, 0.0]), mm(1.0), Sense::Forward).unwrap();
    let e = Extent2d::spanning(
        k.from_step(Point2::new(0.0, -FRAC_PI_2)),
        k.from_step(Point2::new(TAU, FRAC_PI_2)),
    )
    .unwrap();
    let face = (
        Surface::Plane(Plane::new(frame([0.0; 3], z, [1.0, 0.0, 0.0]))),
        rect(x0, -5.0, x1, 5.0),
    );
    [(Surface::Sphere(k), e), face]
}

/// The four pairings of `equator_and_face`: one side a NURBS net, the other analytic, each
/// order. The first two trace the sphere as the field over the face's net, the last two
/// the face's plane over the sphere's net.
fn equator_pairs(x0: f64, x1: f64) -> [[(Surface, Extent2d); 2]; 4] {
    let [s, f] = equator_and_face(x0, x1);
    [
        [s.clone(), nurbs(&f.0, f.1)],
        [nurbs(&f.0, f.1), s.clone()],
        [f.clone(), nurbs(&s.0, s.1)],
        [nurbs(&s.0, s.1), f],
    ]
}

/// The one touch at `(1, 0, 0)`, its uv on each side lifting there.
fn touches_at_the_point(k: usize, pair: &[(Surface, Extent2d); 2], t: &Traced) {
    assert!(t.branches.is_empty() && t.nodes.is_empty(), "{k}: {t:?}");
    let [touch] = t.touches.as_slice() else {
        panic!("{k}: {} touches", t.touches.len());
    };
    let truth = p3([1.0, 0.0, 0.0]);
    assert!(dist(touch.point, truth) <= ACC, "{k}: {touch:?}");
    for ((s, e), uv) in pair.iter().zip(touch.uv) {
        assert!(e.contains_point(uv, 0.0), "{k}: {uv:?}");
        assert!(dist(s.point(uv), truth) <= ACC, "{k}: {uv:?}");
    }
}

/// PF2112 and PF2111 (the pr28313 probe's tan-out): the unit sphere meets the plane `z = 0`
/// in its equator, which the face `x >= 1` of the plane holds at one point, `(1, 0, 0)`, on
/// its side. The truth is that point, a touch, in all four pairings.
///
/// - The sphere's field over the face's net (PF2112): the net's squares on its side `x = 1`
///   are graphs (`g_u > 0`), the side's field `v^2` a double zero at a square's corner, so no
///   sign changed and the answer was empty. The squares' least point lies on the rim, past
///   which no square lies, and the critical test now proves the touch there.
/// - The plane's field over the sphere's net (PF2111): the equator is traced on the net and
///   cut where the face ends; the pieces left were where the feet round to inside the face,
///   two branches `1.3e-8` and `1.5e-8` long from the net's side at `(1, 0, 0)`. A piece cut
///   by the face's side that lies within the coincidence of one point is now that touch.
///
/// The pin (303f928276) answers no curves (its default SMLib route); its own `ssi` route
/// two crossing curves `1.5e-4` long (`rim-graze-point-dropped`).
#[test]
fn an_equator_touching_a_faces_side_is_one_touch() {
    for (k, pair) in equator_pairs(1.0, 5.0).iter().enumerate() {
        let t = trace(pair, &mut Budget::unlimited()).unwrap_or_else(|e| panic!("{k}: {e:?}"));
        touches_at_the_point(k, pair, &t);
    }
}

/// The same equator against faces whose side moves across `x = 1`: in by `1e-3`, `1e-7` and
/// `1e-9` it crosses the side at `(x0, +-sqrt(1 - x0^2), 0)`, `4.5e-5` from the old point at
/// the least, and its arc is kept, ends at the truth; out by `1e-3` the faces do not meet.
/// The face ending at `x = 1` from the other side holds the whole equator. Each as on main.
#[test]
fn an_equator_crossing_or_clearing_a_faces_side_is_traced_as_before() {
    for x0 in [0.999_f64, 1.0 - 1e-7, 1.0 - 1e-9] {
        let y0 = (1.0 - x0 * x0).sqrt();
        let ends = [p3([x0, y0, 0.0]), p3([x0, -y0, 0.0])];
        for (k, pair) in equator_pairs(x0, 5.0).iter().enumerate() {
            let t = trace(pair, &mut Budget::unlimited()).unwrap_or_else(|e| panic!("{k}: {e:?}"));
            assert!(
                t.touches.is_empty() && !t.branches.is_empty(),
                "{x0} {k}: {t:?}"
            );
            let mut met = [false; 2];
            for b in &t.branches {
                let bound = b.certificate.curve.to_surfaces().mm().max(ACC);
                let d = b.curve.domain();
                for i in 0..=50_u32 {
                    let s = d.min() + (d.max() - d.min()) * f64::from(i) / 50.0;
                    let p = p3(b.curve.point(s, Approach::Above).unwrap());
                    let r = fmath::hypot(p.x, p.y);
                    assert!(
                        (r - 1.0).abs() <= bound && p.z.abs() <= bound,
                        "{x0} {k}: {p:?}"
                    );
                    assert!(p.x >= x0 - bound, "{x0} {k}: {p:?}");
                    for (m, e) in met.iter_mut().zip(ends) {
                        *m |= dist(p, e) <= bound;
                    }
                }
            }
            assert!(met.iter().all(|&m| m), "{x0} {k}: {met:?}");
        }
    }
    for (k, pair) in equator_pairs(1.001, 5.0).iter().enumerate() {
        let t = trace(pair, &mut Budget::unlimited()).unwrap_or_else(|e| panic!("{k}: {e:?}"));
        assert!(t.is_empty(), "{k}: {t:?}");
    }
    for (k, pair) in equator_pairs(-5.0, 1.0).iter().enumerate() {
        let t = trace(pair, &mut Budget::unlimited()).unwrap_or_else(|e| panic!("{k}: {e:?}"));
        assert!(t.touches.is_empty() && !t.branches.is_empty(), "{k}: {t:?}");
        let length: f64 = t
            .branches
            .iter()
            .map(|b| {
                let d = b.curve.domain();
                let at = |i: u32| {
                    let s = d.min() + (d.max() - d.min()) * f64::from(i) / 400.0;
                    p3(b.curve.point(s, Approach::Above).unwrap())
                };
                (0..400_u32).map(|i| dist(at(i), at(i + 1))).sum::<f64>()
            })
            .sum();
        assert!((length - TAU).abs() <= 1e-3, "{k}: {length}");
    }
}

/// PF2280 (the negative of PF2111): the equator crosses the face `x >= cos 0.5`'s side at
/// `(cos 0.5, sin 0.5, 0)` at 0.5 rad, transversally, and the sphere's patch ends `1e-7` of
/// longitude before it. The truth is that arc, `1e-7` long, from the patch's rim to the face's
/// side: a real crossing shorter than the coincidence, not a graze. Its piece stays a branch
/// with its ends at the truth; the PF2111 rule (a run within the coincidence of one point is a
/// touch) took it for a touch, which drops a piece the faces' neighbours' curves end on.
#[test]
fn a_short_crossing_at_a_faces_side_stays_a_crossing() {
    let (lo, at) = (0.5 - 1e-7, 0.5_f64);
    let z = [0.0, 0.0, 1.0];
    let k = Sphere::new(frame([0.0; 3], z, [1.0, 0.0, 0.0]), mm(1.0), Sense::Forward).unwrap();
    let e = Extent2d::spanning(
        k.from_step(Point2::new(lo, -FRAC_PI_2)),
        k.from_step(Point2::new(3.0, FRAC_PI_2)),
    )
    .unwrap();
    let s = (Surface::Sphere(k), e);
    let f = (
        Surface::Plane(Plane::new(frame([0.0; 3], z, [1.0, 0.0, 0.0]))),
        rect(fmath::sin_cos(at).1, -5.0, 5.0, 5.0),
    );
    let ends = [lo, at].map(|t| {
        let (s, c) = fmath::sin_cos(t);
        p3([c, s, 0.0])
    });
    let pairs = [
        [s.clone(), nurbs(&f.0, f.1)],
        [nurbs(&f.0, f.1), s.clone()],
        [f.clone(), nurbs(&s.0, s.1)],
        [nurbs(&s.0, s.1), f],
    ];
    for (k, pair) in pairs.iter().enumerate() {
        let t = trace(pair, &mut Budget::unlimited()).unwrap_or_else(|e| panic!("{k}: {e:?}"));
        one_short_branch(k, &t, ends);
    }
}

/// The face `x, y >= c`, `c` `1e-7` below `cos(pi/4)`, and the equator, which clips its
/// corner in an arc `2.8e-7` long from its side `y = c` to its side `x = c`, crossing each at
/// 45 degrees; the arc's ends.
fn corner_clip() -> ([(Surface, Extent2d); 2], [Point3; 2]) {
    let c = core::f64::consts::FRAC_1_SQRT_2 - 1e-7;
    let w = (1.0 - c * c).sqrt();
    let [s, f] = equator_and_face(c, 5.0);
    (
        [s, (f.0, rect(c, c, 5.0, 5.0))],
        [p3([w, c, 0.0]), p3([c, w, 0.0])],
    )
}

/// One branch and no touch, its ends at `ends` within its certified bound, which is below a
/// tenth of the arc.
fn one_short_branch(k: usize, t: &Traced, ends: [Point3; 2]) {
    assert!(t.touches.is_empty(), "{k}: {t:?}");
    let [b] = t.branches.as_slice() else {
        panic!("{k}: {} branches: {t:?}", t.branches.len());
    };
    let bound = b.certificate.curve.to_surfaces().mm();
    assert!(bound <= 1e-8, "{k}: {bound}");
    let d = b.curve.domain();
    let got = [d.min(), d.max()].map(|s| p3(b.curve.point(s, Approach::Above).unwrap()));
    for e in ends {
        assert!(
            got.iter().any(|&g| dist(g, e) <= bound),
            "{k}: {got:?} vs {e:?}"
        );
    }
}

/// PF2280, the corner ([`corner_clip`]), the plane's field over the sphere's net: the truth
/// is the arc, a real crossing of two sides shorter than the coincidence, not a graze, kept
/// as one branch ending at both. Main read it as one touch (PF2111's rule).
#[test]
fn an_arc_clipping_a_faces_corner_stays_a_crossing() {
    let ([s, f], ends) = corner_clip();
    for (k, pair) in [[f.clone(), nurbs(&s.0, s.1)], [nurbs(&s.0, s.1), f]]
        .iter()
        .enumerate()
    {
        let t = trace(pair, &mut Budget::unlimited()).unwrap_or_else(|e| panic!("{k}: {e:?}"));
        one_short_branch(k, &t, ends);
    }
}

/// PF2290, the same corner clip with the sphere's field over the plane's net, either order:
/// the arc's ends are the crossings of two of the net's own sides, each within the window
/// that takes a crossing at a segment's end. Main took both at the net's corner, an arc of
/// no length, and answered empty. The truth is the arc, as above.
#[test]
fn an_arc_clipping_a_net_faces_corner_is_found() {
    let ([s, f], ends) = corner_clip();
    for (k, pair) in [[s.clone(), nurbs(&f.0, f.1)], [nurbs(&f.0, f.1), s]]
        .iter()
        .enumerate()
    {
        let t = trace(pair, &mut Budget::unlimited()).unwrap_or_else(|e| panic!("{k}: {e:?}"));
        one_short_branch(k, &t, ends);
    }
}

/// PF834's shape: a plane's section of a net that runs along a knot line of the net only to
/// rounding over part of an edge. The net is `x = 1000 u`, `y = v` with a crease at the
/// knot line `v = 0` (`z = -1` at `v = -1`, `2 + e` at `v = 1`), and on that line `z = e(u) =
/// k (u - 1/2)^3`; for small `k` the field on the line is within its rounding over a stretch
/// about `u = 1/2` and past it elsewhere, so the edge is not flat (`flat.rs`). The truth of
/// `z = 0` is `v = -e / (1 + e)` where `e >= 0` and `v = -e / 2` where `e < 0`: one branch
/// from `x = 0` to `x = 1000`, crossing the line once at `u = 1/2`. Each pairing traces it,
/// every sampled point within the branch's certificate of the truth at its `x`.
#[test]
fn a_section_along_a_knot_line_to_rounding_over_part_of_an_edge_is_one_branch() {
    for k in [1e-3, 1e-9, 1e-13] {
        let e = |u: f64| k * fmath::powi(u - 0.5, 3);
        let mut points = Vec::new();
        // The Bernstein coefficients of k (u - 1/2)^3.
        for (i, c) in [-0.125, 0.125, -0.125, 0.125].into_iter().enumerate() {
            let x = 1000.0 * f64::from(u32::try_from(i).unwrap()) / 3.0;
            for (y, z) in [(-1.0, -1.0), (0.0, k * c), (1.0, 2.0 + k * c)] {
                points.push([x, y, z]);
            }
        }
        let n = NurbsSurface::new(
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![-1.0, -1.0, 0.0, 1.0, 1.0]).unwrap(),
            PointNet::new(4, 3, points).unwrap(),
            None,
        )
        .unwrap();
        let net = (Surface::Nurbs(Arc::new(n)), rect(0.0, -1.0, 1.0, 1.0));
        let plane = (
            Surface::Plane(Plane::new(frame(
                [0.0; 3],
                [0.0, 0.0, 1.0],
                [1.0, 0.0, 0.0],
            ))),
            rect(-10.0, -10.0, 1010.0, 10.0),
        );
        for pair in [[net.clone(), plane.clone()], [plane, net]] {
            let t =
                trace(&pair, &mut Budget::unlimited()).unwrap_or_else(|err| panic!("{k}: {err:?}"));
            assert!(t.touches.is_empty(), "{k}: {t:?}");
            let [b] = t.branches.as_slice() else {
                panic!("{k}: {} branches", t.branches.len());
            };
            let bound = b.certificate.curve.to_surfaces().mm();
            assert!(bound <= ACC, "{k}: {bound}");
            let d = b.curve.domain();
            let ends = [d.min(), d.max()].map(|s| p3(b.curve.point(s, Approach::Above).unwrap()).x);
            assert!(
                ends.contains(&0.0) && ends.contains(&1000.0),
                "{k}: {ends:?}"
            );
            for i in 0..=200_u32 {
                let s = d.min() + (d.max() - d.min()) * f64::from(i) / 200.0;
                let p = p3(b.curve.point(s, Approach::Above).unwrap());
                let eu = e(p.x / 1000.0);
                let y = if eu >= 0.0 {
                    -eu / (1.0 + eu)
                } else {
                    -eu / 2.0
                };
                let off = fmath::hypot(p.y - y, p.z);
                assert!(off <= bound, "{k}: {p:?} off {off} over {bound}");
            }
        }
    }
}

/// The exact band of a net made again over part of a piece (row PF2450,
/// `Bounds::exact_over`) is never below the
/// piece's own, equals it for a net no rounder than the piece's, and grows with the remade
/// net's `delta` past it: the piece's gradient bound and shift hold over the part.
#[test]
fn a_remade_nets_exact_band_is_never_below_the_pieces() {
    let (forms, nets) = forms_and_nets();
    let mut seen = 0;
    for (ns, ne) in &nets {
        let net = Net::of(ns, ne).unwrap();
        let Some(bbox) = ns.box_over(*ne) else {
            continue;
        };
        for (fs, _, _, _) in &forms {
            let form = Implicit::of(fs).unwrap();
            let Some(b) = crate::general::field::bounds(&form, &bbox, &net, 1e-6) else {
                continue;
            };
            seen += 1;
            assert_eq!(b.exact_over(0.0), b.exact);
            assert_eq!(b.exact_over(net.delta), b.exact);
            let wider = b.exact_over(1e3 * net.delta.max(1e-300));
            assert!(wider > b.exact, "{wider} {}", b.exact);
        }
    }
    assert!(seen > 0);
}

/// The patch of degree 1 by 2 with rows `x` and `y`, each its three control points.
fn two_rows(x: [Point3; 3], y: [Point3; 3]) -> Surface {
    let points = x.into_iter().chain(y).map(Point3::to_array).collect();
    let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let net = PointNet::new(2, 3, points).unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(ku, kv, net, None).unwrap()))
}

/// The wall `(10 u, -t, bend (t + t^2) - drop)` turned 0.7 about `(1, 2, 3)` and moved `far` along x;
/// a flat sheet at `bend` 0.
fn turned_wall(bend: f64, drop: f64, far: f64) -> Surface {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let m = Affine::translation(Vec3::new(far, 0.0, 0.0)) * turn;
    let row = |x: f64| {
        [[0.0, 0.0], [0.5, 0.5], [1.0, 2.0]]
            .map(|[t, z]| m.apply(Point3::new(x, -t, bend * z - drop)))
    };
    two_rows(row(0.0), row(10.0))
}

/// Row PF6943: points near a plane make a planar patch only where its normals are nearer the
/// plane's than the plane. The strip `(10 v, w u, 2 s v (1 - v))` faces along z; the plane
/// through its centre, its farthest corner and the one farthest off that line leans from z by
/// `atan(2 s / 3 w)`, 39 degrees at `s = 1.2 w` and 50 at `1.8 w`, both within the fit's slack.
#[test]
fn a_planar_patch_faces_along_its_planes_normal() {
    let w = 1e-11;
    let strip = |s: f64| {
        let row = |y: f64| [[0.0, 0.0], [5.0, s], [10.0, 0.0]].map(|[x, z]| Point3::new(x, y, z));
        two_rows(row(0.0), row(w))
    };
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let planar = |s: &Surface, e: &Extent2d| Implicit::planar(s, e).is_some();
    assert!(planar(&strip(1.2 * w), &whole), "39 degrees");
    assert!(!planar(&strip(1.8 * w), &whole), "50 degrees");

    let across = |r: f64| Extent2d::from_bounds(0.953_125 - r, 0.1, 0.953_125 + r, 0.2).unwrap();
    for far in [0.0, 2000.0] {
        // four ulps either side: a planar curve of the wall
        let wall = turned_wall(1.0, 0.0, far);
        assert!(!planar(&wall, &across(4.0 * f64::EPSILON)), "far {far}");
        // a flat sheet, and its strip a millionth of a millimetre wide
        let sheet = turned_wall(0.0, 0.0, far);
        assert!(planar(&sheet, &whole), "far {far}");
        assert!(planar(&sheet, &across(5e-8)), "far {far}");
    }
}

/// Row PF6943: the strip of the wall against the sheet it stands on, as the pair check asked
/// them: they meet at the strip's one point at `t = 0` only. No branch may run on off the wall.
#[test]
fn a_strip_of_rounding_width_gives_no_branch_off_its_wall() {
    use scx_curve::Curve;
    let r = 4.0 * f64::EPSILON;
    let thin = Extent2d::from_bounds(0.953_125 - r, 0.0, 0.953_125 + r, 0.2).unwrap();
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    for far in [0.0, 2000.0] {
        let (wall, sheet) = (turned_wall(1.0, 0.0, far), turned_wall(0.0, 0.0, far));
        let acc = [Accuracy::ZERO; 2];
        let within = Length::from_mm(1e-5);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let res = Resolution::default();
        let got = intersect(
            &wall,
            &thin,
            &sheet,
            &whole,
            acc,
            res,
            within,
            &mut budget,
            &stop,
        );
        let Ok(traced) = got else {
            continue;
        };
        for br in &traced.branches {
            let d = br.curve.domain();
            let curve = Curve::Nurbs(br.curve.clone());
            for k in 0..=8 {
                let t = d.min() + d.length() * f64::from(k) / 8.0;
                let off = (wall.point(br.pcurves[0].point(t)) - curve.point(t)).length();
                assert!(off <= 1e-5, "far {far}: {off:e} off the wall");
            }
        }
    }
}

/// Row PF6943: a cell 1e-4 mm wide each way, as a blend's rib asks beside a corner, of the wall
/// through the sheet at `t = 0.2`: read as before, one branch along that line, on both.
#[test]
fn a_small_square_cell_keeps_its_crossing() {
    use scx_curve::Curve;
    let cell = Extent2d::from_bounds(0.5, 0.199_95, 0.500_01, 0.200_05).unwrap();
    let near = Extent2d::from_bounds(0.4, 0.1, 0.6, 0.3).unwrap();
    for far in [0.0, 2000.0] {
        let (wall, sheet) = (turned_wall(1.0, 0.24, far), turned_wall(0.0, 0.0, far));
        assert!(Implicit::planar(&wall, &cell).is_none());
        assert!(Implicit::planar(&sheet, &cell).is_some());
        let acc = [Accuracy::ZERO; 2];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let (res, within) = (Resolution::default(), Length::from_mm(1e-5));
        let traced = intersect(
            &wall,
            &cell,
            &sheet,
            &near,
            acc,
            res,
            within,
            &mut budget,
            &stop,
        )
        .unwrap();
        assert_eq!(traced.branches.len(), 1, "far {far}");
        let br = &traced.branches[0];
        let (d, curve) = (br.curve.domain(), Curve::Nurbs(br.curve.clone()));
        let line = [0.5, 0.500_01].map(|u| sheet.point(Point2::new(u, 0.2)));
        let along = (line[1] - line[0]).normalized().unwrap().as_vec();
        let ends = (curve.point(d.max()) - curve.point(d.min())).length();
        assert!((ends - 1e-4).abs() <= 1e-6, "far {far}: {ends:e} long");
        for k in 0..=8 {
            let p = curve.point(d.min() + d.length() * f64::from(k) / 8.0);
            let off = along.cross(p - line[0]).length();
            assert!(off <= 1e-6, "far {far}: {off:e} off the line");
        }
    }
}
