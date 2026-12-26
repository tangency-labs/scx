// Written for solidcorex. Apache-2.0.
//! A cylinder and a ring torus at a swept corner (row PF1723, SolidCraft's sweep of a circle
//! round a corner into an arc out of the corner's plane): the line run's wall, a cylinder of
//! radius 2 along `x`, against the arc run's tube, radius 2 about a centre circle of radius 10
//! whose axis is the `x` axis raised by 10. The axes are parallel and the tube's inner
//! equator touches the cylinder at the corner, so the curves cross themselves there: two
//! tangent nodes at `(20, 0, +-2)`. The surfaces and boxes are those the corner's union asks.
//! The closed form (`general::tube`) answers in either order of the operands.
//!
//! In the corner's plane (the arc about `z`, centre `(10, 0, 0)`) the line run's axis passes
//! through the tube's centre square to its axis: the curves are the cylinder against the
//! parabolic cylinders `rho - 10 = +-y`, crossing at tangent nodes `(20, 0, +-2)` (and
//! `(0, 0, +-2)`, outside the tube's quarter turn).

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath::hypot;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::general::{CurveBound, End, Ends, NodeKind, OnSurface, Traced, intersect};
use scx_surface::{Cylinder, Surface, Torus};

fn ex(a: f64, b: f64, c: f64, d: f64) -> Extent2d {
    Extent2d::from_bounds(a, b, c, d).unwrap()
}

/// The line run's wall over the run and its lead.
fn wall() -> (Surface, Extent2d) {
    let c = Cylinder::new(
        Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap(),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    (Surface::Cylinder(c), ex(0.0, 0.0, 12.566370614359172, 22.0))
}

/// The arc run's tube over its quarter turn, a rounding past its start.
fn tube() -> (Surface, Extent2d) {
    let t = Torus::new(
        Frame::new(Point3::new(20.0, 0.0, 10.0), Vec3::X, -Vec3::Z).unwrap(),
        Length::from_mm(10.0),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    (
        Surface::Torus(t),
        ex(-0.0014793443188034776, 0.0, 0.25, 1.0),
    )
}

/// The arc run's tube in the corner's plane, over its quarter turn a rounding past its
/// start.
fn flat_tube() -> (Surface, Extent2d) {
    let t = Torus::new(
        Frame::new(Point3::new(10.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        Length::from_mm(10.0),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    (
        Surface::Torus(t),
        ex(-0.0014793443188034776, 0.0, 0.25, 1.0),
    )
}

fn traced(torus_first: bool) -> Traced {
    traced_with(tube(), torus_first, 1e-5)
}

/// The pair asked at the resolution `1e-5`, each branch within `within`.
fn traced_with(tube: (Surface, Extent2d), torus_first: bool, within: f64) -> Traced {
    let ((a, ae), (b, be)) = if torus_first {
        (tube, wall())
    } else {
        (wall(), tube)
    };
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let acc = |mm: f64| Accuracy::new(Length::from_mm(mm)).unwrap();
    let accs = if torus_first {
        [acc(1.1066519668199048e-6), acc(0.0)]
    } else {
        [acc(0.0), acc(1.1066519668199048e-6)]
    };
    intersect(
        &a,
        &ae,
        &b,
        &be,
        accs,
        res,
        Length::from_mm(within),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("torus first {torus_first}: {e:?}"))
}

/// The distances of `p` from the cylinder and from the torus.
fn off(p: [f64; 3]) -> [f64; 2] {
    let [x, y, z] = p;
    let cyl = (hypot(y, z) - 2.0).abs();
    let rho = hypot(y, z - 10.0);
    let tor = (hypot(rho - 10.0, x - 20.0) - 2.0).abs();
    [cyl, tor]
}

/// The distances of `p` from the cylinder and from the in-plane torus.
fn flat_off(p: [f64; 3]) -> [f64; 2] {
    let [x, y, z] = p;
    let cyl = (hypot(y, z) - 2.0).abs();
    let rho = hypot(x - 10.0, y);
    let tor = (hypot(rho - 10.0, z) - 2.0).abs();
    [cyl, tor]
}

/// The pair's nodes, branches and certificates, as both tests check them.
fn checked(
    t: &Traced,
    off: fn([f64; 3]) -> [f64; 2],
    nodes: &[Point3],
    within: f64,
) -> (usize, usize) {
    assert!(t.owed.is_none(), "{:?}", t.owed);
    assert!(t.coincident.is_empty() && t.touches.is_empty());
    let crossing: Vec<Point3> = t
        .nodes
        .iter()
        .filter(|n| n.kind == NodeKind::Crossing)
        .map(|n| n.point)
        .collect();
    assert_eq!(crossing.len(), nodes.len(), "{:?}", t.nodes);
    for q in nodes {
        assert!(
            crossing.iter().any(|p| (*p - *q).length() <= 1e-12),
            "{q:?} {crossing:?}"
        );
    }
    for b in &t.branches {
        let CurveBound::ToIntersection(to) = b.certificate.curve else {
            panic!("{:?}", b.certificate)
        };
        let on = b.certificate.on_surface.map(|o| match o {
            OnSurface::Within(l) => l.mm(),
            other @ OnSurface::Exact => panic!("{other:?}"),
        });
        assert!(
            to.mm() <= within && on.iter().all(|o| *o <= within),
            "{:?}",
            b.certificate
        );
        let c = &b.curve;
        for w in c.knots().windows(2) {
            let p = c.point(w[0], scx_nurbs::Approach::Above).unwrap();
            let [dc, dt] = off(p);
            assert!(dc <= 1e-12 && dt <= 1e-12, "{p:?} {dc} {dt}");
        }
        if let Ends::Open { start, end } = b.ends {
            for e in [start, end] {
                if let End::Node(i) = e {
                    assert!(i < t.nodes.len());
                }
            }
        }
    }
    (t.branches.len(), t.nodes.len())
}

/// PF1723 slice 2: in the corner's plane the general method refused at the tangent node
/// (`Unresolved` at `(20, 0, 2)`); the square-axes closed form answers in either order.
#[test]
fn a_cylinder_through_a_torus_s_centre_square_to_its_axis_meets_it_in_closed_form() {
    let nodes = [Point3::new(20.0, 0.0, 2.0), Point3::new(20.0, 0.0, -2.0)];
    let counts: Vec<(usize, usize)> = [true, false]
        .into_iter()
        .map(|first| {
            checked(
                &traced_with(flat_tube(), first, 1e-5),
                flat_off,
                &nodes,
                1e-5,
            )
        })
        .collect();
    assert_eq!(counts[0], counts[1], "{counts:?}");
    // four pieces leave the nodes into the quarter turn: each node's two curves on the turn's
    // side
    assert!(counts[0].0 >= 4, "{counts:?}");
}

/// The check asks the pair within a sixteenth of its allowance (`scx-check` cross.rs
/// `WITHIN`), under the vertices' residual over the normals' sine beside the nodes: the
/// closed form still answers there, its spans beside a node bounded by the curves'
/// smoothness in the cylinder's angle (`general::tube` "Beside a node"), where it fell to
/// the general method, whose answer claimed about 2e-3.
#[test]
fn the_square_closed_form_meets_the_check_s_bar_beside_its_nodes() {
    let within = 1e-5 / 16.0;
    let nodes = [Point3::new(20.0, 0.0, 2.0), Point3::new(20.0, 0.0, -2.0)];
    for first in [true, false] {
        checked(
            &traced_with(flat_tube(), first, within),
            flat_off,
            &nodes,
            within,
        );
    }
}

/// The same out of the corner's plane, axes parallel (PF1723 slice 3): beside the tangent
/// nodes the signed root is smooth, so the spans there are bounded by its second
/// derivative (`general::tube` "Beside a node"), where the check's pair fell to the general
/// method and landed at its allowance.
#[test]
fn the_parallel_closed_form_meets_the_check_s_bar_beside_its_nodes() {
    let within = 1e-5 / 16.0;
    let nodes = [Point3::new(20.0, 0.0, 2.0), Point3::new(20.0, 0.0, -2.0)];
    for first in [true, false] {
        checked(&traced_with(tube(), first, within), off, &nodes, within);
    }
}

/// Before PF1723 the closed form bounded each surface over the other's box when the torus
/// came second, found no bound for the cylinder over the torus's turns, and left the pair to
/// the general method, which refused at the tangent nodes.
#[test]
fn a_cylinder_and_a_torus_on_parallel_axes_meet_in_closed_form_in_either_order() {
    let counts: Vec<(usize, usize)> = [true, false]
        .into_iter()
        .map(|first| {
            let t = traced(first);
            assert!(t.owed.is_none(), "{:?}", t.owed);
            assert!(t.coincident.is_empty() && t.touches.is_empty());
            // the two tangent nodes, exactly
            let crossing: Vec<Point3> = t
                .nodes
                .iter()
                .filter(|n| n.kind == NodeKind::Crossing)
                .map(|n| n.point)
                .collect();
            assert_eq!(crossing.len(), 2, "{:?}", t.nodes);
            for z in [2.0, -2.0] {
                assert!(
                    crossing
                        .iter()
                        .any(|p| (*p - Point3::new(20.0, 0.0, z)).length() <= 1e-12),
                    "{crossing:?}"
                );
            }
            for b in &t.branches {
                let CurveBound::ToIntersection(to) = b.certificate.curve else {
                    panic!("{:?}", b.certificate)
                };
                let on = b.certificate.on_surface.map(|o| match o {
                    OnSurface::Within(l) => l.mm(),
                    other @ OnSurface::Exact => panic!("{other:?}"),
                });
                assert!(
                    to.mm() <= 1e-5 && on.iter().all(|o| *o <= 1e-5),
                    "{:?}",
                    b.certificate
                );
                // every polyline vertex is a point of the closed form
                let c = &b.curve;
                let k = c.knots();
                for w in k.windows(2) {
                    let p = c.point(w[0], scx_nurbs::Approach::Above).unwrap();
                    let [dc, dt] = off(p);
                    assert!(dc <= 1e-12 && dt <= 1e-12, "{p:?} {dc} {dt}");
                }
                if let Ends::Open { start, end } = b.ends {
                    for e in [start, end] {
                        if let End::Node(i) = e {
                            assert!(i < t.nodes.len());
                        }
                    }
                }
            }
            (t.branches.len(), t.nodes.len())
        })
        .collect();
    assert_eq!(counts[0], counts[1], "{counts:?}");
}

/// The vertices of each branch of `t`.
fn vertex_counts(t: &Traced) -> Vec<usize> {
    t.branches
        .iter()
        .map(|b| {
            // a vertex is a distinct knot, whatever its multiplicity (a polyline's are
            // single, a cubic's double or triple)
            let mut k = b.curve.knots().to_vec();
            k.dedup();
            k.len()
        })
        .collect()
}

/// SD122: the closed form's pcurve spans are held by the quadrics' own second-partial
/// bounds (a turn's arcs' second rate times the radii), not by their NURBS forms' hulls,
/// which gave the whole-turn cylinder 6412 where about `1.11 / r_k` holds, so the branches
/// carried 1.4k to 10k vertices at the union's bar (5k for square axes) and 14.5k at the
/// check's. Then at most 836 (parallel) and 951 (square), and 2359 and 2683 at the check's
/// bar, as polylines, where the general method's cubic answers carry 120 to 260.
///
/// PF2292: the branches are cubics through the same kind of vertices, and a span's bound is
/// its chord's plus the cubic's bulge off the chord, `|t h - d| / 4`, about `k h^2 / 8` on a
/// curve of curvature `k`: the chord's own sag. With the bound up to twice the chord's, a
/// span meeting the bar is at least `1 / sqrt 2` of the chord's length, so the vertices are
/// at most `sqrt 2` times the polylines' (1182, 1345, 3336, 3794); 995, 1091, 2813 and 3080
/// now. The ceilings are those.
#[test]
fn the_closed_forms_branches_carry_few_vertices() {
    let cases = [
        ("parallel", traced_with(tube(), true, 1e-5)),
        ("parallel", traced_with(tube(), false, 1e-5)),
        (
            "parallel at the check's bar",
            traced_with(tube(), true, 1e-5 / 16.0),
        ),
        (
            "parallel at the check's bar",
            traced_with(tube(), false, 1e-5 / 16.0),
        ),
        ("square", traced_with(flat_tube(), true, 1e-5)),
        ("square", traced_with(flat_tube(), false, 1e-5)),
        (
            "square at the check's bar",
            traced_with(flat_tube(), true, 1e-5 / 16.0),
        ),
        (
            "square at the check's bar",
            traced_with(flat_tube(), false, 1e-5 / 16.0),
        ),
    ];
    let counts: Vec<(&str, Vec<usize>)> =
        cases.iter().map(|(n, t)| (*n, vertex_counts(t))).collect();
    eprintln!("{counts:?}");
    for (name, c) in &counts {
        let most = match (name.starts_with("square"), name.ends_with("bar")) {
            (false, false) => 1182,
            (true, false) => 1345,
            (false, true) => 3336,
            (true, true) => 3794,
        };
        assert!(c.iter().all(|n| *n <= most), "{name}: {c:?}");
    }
}

/// The arc run's lead out of the corner's plane (PF1751): a cylinder of the tube's radius
/// along `y`, its axis on the tangent of the tube's centre circle at the corner, ending on
/// the start meridian's plane, over the half turn the check's face 13 keeps (`x >= 20`).
fn lead() -> (Surface, Extent2d) {
    let c = Cylinder::new(
        Frame::new(Point3::new(20.0, -2.20401, 0.0), Vec3::Y, -Vec3::X).unwrap(),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    (
        Surface::Cylinder(c),
        ex(
            3.141592653589784,
            0.20400999999999925,
            9.424777960769394,
            2.2040100000000016,
        ),
    )
}

/// The tube as the check's face 14 carries it, its uv box reaching past the start meridian
/// (`u < 0`) by its pcurves' hull, and round more than a whole turn of the tube.
fn lead_tube() -> (Surface, Extent2d) {
    let t = Torus::new(
        Frame::new(Point3::new(20.0, 0.0, 10.0), Vec3::X, -Vec3::Z).unwrap(),
        Length::from_mm(10.0),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    (
        Surface::Torus(t),
        ex(
            -0.0014036101927111801,
            -0.2500125751467192,
            0.25000000000000067,
            0.7630162403241608,
        ),
    )
}

/// `a` against `b`, at the resolution `1e-5`, each branch within `within`.
fn traced_pair(a: &(Surface, Extent2d), b: &(Surface, Extent2d), within: f64) -> Traced {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let acc = |s: &Surface| {
        let mm = if matches!(s, Surface::Torus(_)) {
            1.1066519668199048e-6
        } else {
            0.0
        };
        Accuracy::new(Length::from_mm(mm)).unwrap()
    };
    intersect(
        &a.0,
        &a.1,
        &b.0,
        &b.1,
        [acc(&a.0), acc(&b.0)],
        res,
        Length::from_mm(within),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
}

/// The distances of `p` from the lead and from its tube.
fn lead_off(p: [f64; 3]) -> [f64; 2] {
    let [x, y, z] = p;
    let cyl = (hypot(x - 20.0, z) - 2.0).abs();
    let rho = hypot(y, z - 10.0);
    let tor = (hypot(rho - 10.0, x - 20.0) - 2.0).abs();
    [cyl, tor]
}

/// A touching pair's branches (`general::tube` "Touching"): the contact arcs on the
/// meridian `y = 0` (`(x - 20)^2 + z^2 = 4`), the crossing arcs on the loop
/// (`y^2 = 4 R r |cos tau|`), every vertex on both surfaces, each certificate within
/// `within`; returns the
/// contact and crossing branches' counts and the crossing arcs' farthest `|y|`.
fn touching(t: &Traced, within: f64) -> (usize, usize, f64) {
    assert!(t.owed.is_none(), "{:?}", t.owed);
    assert!(t.coincident.is_empty() && t.touches.is_empty());
    let (mut contact, mut crossing, mut far) = (0, 0, 0.0_f64);
    for b in &t.branches {
        let on = b.certificate.on_surface.map(|o| match o {
            OnSurface::Within(l) => l.mm(),
            other @ OnSurface::Exact => panic!("{other:?}"),
        });
        let (to, meridian) = match b.certificate.curve {
            CurveBound::ToSurfaces(d) => (d.mm(), true),
            CurveBound::ToIntersection(d) => (d.mm(), false),
        };
        assert!(
            to <= within && on.iter().all(|o| *o <= within),
            "{:?}",
            b.certificate
        );
        let c = &b.curve;
        for w in c.knots().windows(2) {
            let p = c.point(w[0], scx_nurbs::Approach::Above).unwrap();
            let [dc, dt] = lead_off(p);
            assert!(dc <= 1e-12 && dt <= 1e-12, "{p:?} {dc} {dt}");
            if meridian {
                assert!(p[1].abs() <= 1e-12, "{p:?}");
            } else {
                far = far.max(p[1].abs());
            }
        }
        if meridian {
            contact += 1;
        } else {
            crossing += 1;
        }
    }
    (contact, crossing, far)
}

/// PF1751: the out-of-plane corner's check pair, the arc run's lead against the tube, which
/// touch along the start meridian. The check's ask refused `Unresolved` at `(20, 0, -2)`: the
/// tube's box reaches past the meridian, so `analytic::bend` (which needs the extents on
/// either side of it) declines, and the general method cannot trace a contact curve. The
/// closed form gives the lead's half of the meridian (two contact arcs, split at the node
/// `(22, 0, 0)`) and the loop's two short stretches from that node into the box's overshoot
/// (`y < 0`, under 0.1 long), at the union's bar and the check's, in either order.
#[test]
fn a_leg_touching_its_tube_along_a_meridian_meets_it_in_closed_form() {
    for within in [1e-5, 1e-5 / 16.0] {
        for first in [true, false] {
            let t = if first {
                traced_pair(&lead(), &lead_tube(), within)
            } else {
                traced_pair(&lead_tube(), &lead(), within)
            };
            let node = Point3::new(22.0, 0.0, 0.0);
            let crossing: Vec<&Point3> = t
                .nodes
                .iter()
                .filter(|n| n.kind == NodeKind::Crossing)
                .map(|n| &n.point)
                .collect();
            assert_eq!(crossing.len(), 1, "{:?}", t.nodes);
            assert!((*crossing[0] - node).length() <= 1e-12, "{crossing:?}");
            let (contact, cross, far) = touching(&t, within);
            assert_eq!((contact, cross), (2, 2), "{within} {first}");
            assert!(far > 0.0 && far < 0.1, "{far}");
        }
    }
}

/// The same pair over the whole lead (both halves, `y` from -10 to 10) and the whole tube,
/// its seam away from the meridian: the whole circle in contact and the whole loop, which
/// reaches `|y| = 2 sqrt(R r)` at the circle's far side (`tau = pi`).
#[test]
fn a_touching_pair_over_whole_surfaces_gives_the_circle_and_the_loop() {
    let c = Cylinder::new(
        Frame::new(Point3::new(20.0, -10.0, 0.0), Vec3::Y, -Vec3::X).unwrap(),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    let whole_lead = (Surface::Cylinder(c), ex(0.0, 0.0, 12.566370614359172, 20.0));
    let t = Torus::new(
        Frame::new(Point3::new(20.0, 0.0, 10.0), Vec3::X, Vec3::Z).unwrap(),
        Length::from_mm(10.0),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    let whole_tube = (Surface::Torus(t), ex(0.0, 0.0, 1.0, 1.0));
    for first in [true, false] {
        let t = if first {
            traced_pair(&whole_lead, &whole_tube, 1e-5)
        } else {
            traced_pair(&whole_tube, &whole_lead, 1e-5)
        };
        let (contact, cross, far) = touching(&t, 1e-5);
        assert!(contact >= 2 && cross >= 2, "{contact} {cross}");
        let lobe = 2.0 * 20.0_f64.sqrt();
        assert!((far - lobe).abs() < 1e-3, "{far} {lobe}");
        let nodes: Vec<Point3> = t
            .nodes
            .iter()
            .filter(|n| n.kind == NodeKind::Crossing)
            .map(|n| n.point)
            .collect();
        for q in [Point3::new(22.0, 0.0, 0.0), Point3::new(18.0, 0.0, 0.0)] {
            assert!(
                nodes.iter().any(|p| (*p - q).length() <= 1e-12),
                "{q:?} {nodes:?}"
            );
        }
    }
}

/// Row PF2206: the touching pair's loop as its nodes see it (`general::touching_loop`): the
/// two nodes, the lead's axis, the way out from the tube's axis and `1 / (4 R)`; every
/// vertex of a crossing branch stands towards the tube's axis by exactly that times the
/// square of its run along the lead (`z = y^2 / 40`), and the pair in either order reads the
/// same loop. A lead a hair off the tangent is no touching pair.
#[test]
fn a_touching_pairs_loop_is_a_parabola_seen_from_its_nodes() {
    let (lead, tube) = (lead(), lead_tube());
    let Some(l) = scx_ssi::general::touching_loop(&lead.0, &tube.0) else {
        panic!("a touching pair")
    };
    assert_eq!(scx_ssi::general::touching_loop(&tube.0, &lead.0), Some(l));
    let has = |q: Point3| l.nodes.iter().any(|n| (*n - q).length() <= 1e-12);
    assert!(
        has(Point3::new(22.0, 0.0, 0.0)) && has(Point3::new(18.0, 0.0, 0.0)),
        "{l:?}"
    );
    assert!(l.axis.cross(Vec3::Y).length() <= 1e-15, "{l:?}");
    assert!((l.out + Vec3::Z).length() <= 1e-15, "{l:?}");
    assert_eq!(l.coefficient, 0.025);
    let t = traced_pair(&lead, &tube, 1e-5);
    let mut seen = 0;
    for b in &t.branches {
        if matches!(b.certificate.curve, CurveBound::ToSurfaces(_)) {
            continue;
        }
        for w in b.curve.knots().windows(2) {
            let p = b.curve.point(w[0], scx_nurbs::Approach::Above).unwrap();
            assert!((p[2] - l.coefficient * p[1] * p[1]).abs() <= 1e-12, "{p:?}");
            seen += 1;
        }
    }
    assert!(seen > 2);
    let off = Cylinder::new(
        Frame::new(Point3::new(20.0, -10.0, 1e-9), Vec3::Y, -Vec3::X).unwrap(),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    assert_eq!(
        scx_ssi::general::touching_loop(&Surface::Cylinder(off), &tube.0),
        None
    );
}

/// Row PF2363 (20516's cylinder with a flat, its rim's round against the flat's): a torus of
/// radius `8` about `z` and a cylinder of radius `2` along `x` through `y = 4`, square axes
/// with `R - |c| = 2 r_k`, where `X` falls to zero on a piece of the closed form. The case's
/// numbers put `R - |c| - 2 r_k` a rounding (`3e-15`) above zero: the square form took the
/// pair and its walk crawled at steps of `2e-15`, without end. Within `cu`'s rounding the
/// pair is the equality's, not the closed form's: the general method answers it, here over
/// the whole surfaces, at once. The pair touches at five points, each a crossing of two
/// branches: `(0, 6, 0)` on the torus's inner equator, and `(+-4 sqrt 3, 4, +-2)` on its top
/// and bottom circles. `(0, 6, 0)` lies on the cylinder's seam; it was refused `Unresolved`
/// there while the touch end's tangency came back a rounding past the seam (row PF2510).
#[test]
fn a_square_pair_at_its_node_gap_to_rounding_is_the_general_method_s() {
    let t = Torus::new(
        Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        Length::from_mm(8.000000000000002),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    let o = Point3::new(
        -10.000000000000002,
        3.999999999999999,
        -7.105427357601002e-15,
    );
    let k = Cylinder::new(
        Frame::new(o, Vec3::X, Vec3::Y).unwrap(),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    let (a, b) = (Surface::Torus(t), Surface::Cylinder(k));
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let within = Length::from_mm(1e-5);
    let whole = [
        ex(0.0, 0.0, 1.0, 1.0),
        ex(0.0, 0.0, 12.566370614359172, 20.0),
    ];
    assert!(!scx_ssi::general::in_closed_form(
        &a, &whole[0], &b, &whole[1], res, within
    ));
    let acc = Accuracy::new(Length::from_mm(0.0)).unwrap();
    let got = intersect(
        &a,
        &ex(0.0, 0.0, 1.0, 1.0),
        &b,
        &ex(0.0, 0.0, 12.566370614359172, 20.0),
        [acc, acc],
        res,
        within,
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    let got = got.unwrap_or_else(|e| panic!("{e:?}"));
    assert!(got.touches.is_empty());
    let r3 = 4.0 * 3f64.sqrt();
    let mut truth = vec![[0.0, 6.0, 0.0]];
    for (x, z) in [(r3, 2.0), (r3, -2.0), (-r3, 2.0), (-r3, -2.0)] {
        truth.push([x, 4.0, z]);
    }
    let crossings: Vec<_> = got
        .nodes
        .iter()
        .filter(|n| n.kind == NodeKind::Crossing)
        .collect();
    assert_eq!(crossings.len(), truth.len(), "{:?}", got.nodes);
    for t in &truth {
        let at = Point3::new(t[0], t[1], t[2]);
        let Some(i) = got
            .nodes
            .iter()
            .position(|n| (n.point - at).length() <= 1e-5)
        else {
            panic!("no node at {t:?}: {:?}", got.nodes)
        };
        assert_eq!(got.nodes[i].kind, NodeKind::Crossing);
        // Two branches crossing: four ends there.
        let ends = got
            .branches
            .iter()
            .flat_map(|b| match b.ends {
                Ends::Open { start, end } => vec![start, end],
                Ends::Closed => vec![],
            })
            .filter(|e| *e == End::Node(i))
            .count();
        assert_eq!(ends, 4, "{t:?}");
    }
    // On the torus (radius 8 about z, tube 2) and the cylinder (radius 2 about y = 4,
    // z = 0) along every branch.
    for b in &got.branches {
        let d = b.curve.domain();
        for i in 0..=20 {
            let s = d.min() + (d.max() - d.min()) * f64::from(i) / 20.0;
            let [x, y, z] = b.curve.point(s, scx_nurbs::Approach::Above).unwrap();
            let cyl = (hypot(y - 4.0, z) - 2.0).abs();
            let tor = (hypot(hypot(x, y) - 8.0, z) - 2.0).abs();
            assert!(cyl <= 1e-5 && tor <= 1e-5, "{x} {y} {z}: {cyl} {tor}");
        }
    }
}

/// Row PF2620 (SolidCraft's handle swept with a circle: the line run's wall against the arc
/// run's tube, `R - |c| = 8e-9`): the lead's axis a secant of the tube's centre circle, `e`
/// in from the tangent (`general::tube` "Secant"). The meridian circle of the touching pair
/// parts into two near loops, `X^2 = e (2 R - e + 2 r sign(c) cos tau)` along the lead, and
/// the crossing loop reaches `X = 0` beside the circle's nodes; the four nodes are at
/// `tau = +- pi / 2`, `X = +- sqrt(e (2 R - e))`. Over the whole surfaces, in either order,
/// the closed form answers: every vertex on both surfaces, four crossing nodes where the
/// form puts them, each with four branch ends, the crossing loop out to `|X| = sqrt(4 r
/// (1 + delta) (2 R - e))`. Before PF2620 the pair fell to the general method, which took
/// seconds and left the check's ask unresolved.
#[test]
fn a_lead_a_hair_inside_the_tangent_meets_its_tube_in_closed_form() {
    let t = Torus::new(
        Frame::new(Point3::new(20.0, 0.0, 10.0), Vec3::X, Vec3::Z).unwrap(),
        Length::from_mm(10.0),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    let whole_tube = (Surface::Torus(t), ex(0.0, 0.0, 1.0, 1.0));
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    for e in [8e-9, 1e-3, 1.0] {
        let c = Cylinder::new(
            Frame::new(Point3::new(20.0, -10.0, e), Vec3::Y, -Vec3::X).unwrap(),
            Length::from_mm(2.0),
            Sense::Forward,
        )
        .unwrap();
        let whole_lead = (Surface::Cylinder(c), ex(0.0, 0.0, 12.566370614359172, 20.0));
        assert!(scx_ssi::general::in_closed_form(
            &whole_lead.0,
            &whole_lead.1,
            &whole_tube.0,
            &whole_tube.1,
            res,
            Length::from_mm(1e-5)
        ));
        assert_eq!(
            scx_ssi::general::touching_loop(&whole_lead.0, &whole_tube.0),
            None
        );
        // on the lead (radius 2 about `x = 20`, `z = e`) and the tube
        let off = |p: [f64; 3]| {
            let [x, y, z] = p;
            let cyl = (hypot(x - 20.0, z - e) - 2.0).abs();
            let tor = (hypot(hypot(y, z - 10.0) - 10.0, x - 20.0) - 2.0).abs();
            [cyl, tor]
        };
        let delta = e / 4.0;
        let k = 20.0 - e;
        let xn = (e * k).sqrt();
        let lobe = (4.0 * (1.0 + delta) * k).sqrt();
        // `c = e - 10` rounds by up to half an ulp of 10, which moves `X_n` along the lead by
        // that times `K / (2 X_n)`: the node stands within that of the exact one
        let near = 0.5 * 10.0_f64.next_up() - 5.0;
        let node_within = near * k / (2.0 * xn) + 1e-12;
        for first in [true, false] {
            let t = if first {
                traced_pair(&whole_lead, &whole_tube, 1e-5)
            } else {
                traced_pair(&whole_tube, &whole_lead, 1e-5)
            };
            assert!(t.owed.is_none(), "{e} {:?}", t.owed);
            assert!(t.coincident.is_empty() && t.touches.is_empty(), "{e}");
            let mut far = 0.0_f64;
            for b in &t.branches {
                assert!(
                    matches!(b.certificate.curve, CurveBound::ToIntersection(d) if d.mm() <= 1e-5),
                    "{e}: {:?}",
                    b.certificate
                );
                for w in b.curve.knots().windows(2) {
                    let p = b.curve.point(w[0], scx_nurbs::Approach::Above).unwrap();
                    let [dc, dt] = off(p);
                    assert!(dc <= 1e-12 && dt <= 1e-12, "{e}: {p:?} {dc} {dt}");
                    far = far.max(p[1].abs());
                }
            }
            assert!((far - lobe).abs() < 1e-3, "{e}: {far} {lobe}");
            for (x, y) in [(22.0, xn), (22.0, -xn), (18.0, xn), (18.0, -xn)] {
                let q = Point3::new(x, y, e);
                let Some(i) = t
                    .nodes
                    .iter()
                    .position(|n| (n.point - q).length() <= node_within)
                else {
                    panic!("{e}: no node at {q:?}: {:?}", t.nodes)
                };
                assert_eq!(t.nodes[i].kind, NodeKind::Crossing, "{e}");
                let ends = t
                    .branches
                    .iter()
                    .flat_map(|b| match b.ends {
                        Ends::Open { start, end } => vec![start, end],
                        Ends::Closed => vec![],
                    })
                    .filter(|x| *x == End::Node(i))
                    .count();
                assert_eq!(ends, 4, "{e}: {q:?}");
            }
        }
    }
}

/// A torus about `z` at the origin (`R = 10`, `r = 2`) and a cylinder along `x` through
/// `(0, 10, h)`, radius `rk`, over the whole torus and 24 of the cylinder's length.
fn near_pair(rk: f64, h: f64) -> Traced {
    let t = Torus::new(
        Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
        Length::from_mm(10.0),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    let c = Cylinder::new(
        Frame::new(Point3::new(-12.0, 10.0, h), Vec3::X, Vec3::Y).unwrap(),
        Length::from_mm(rk),
        Sense::Forward,
    )
    .unwrap();
    let (a, b) = (Surface::Torus(t), Surface::Cylinder(c));
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let within = Length::from_mm(1e-5);
    let (ae, be) = (
        ex(0.0, 0.0, 1.0, 1.0),
        ex(0.0, 0.0, core::f64::consts::TAU * rk, 24.0),
    );
    assert!(scx_ssi::general::in_closed_form(
        &a, &ae, &b, &be, res, within
    ));
    let acc = Accuracy::new(Length::from_mm(0.0)).unwrap();
    intersect(
        &a,
        &ae,
        &b,
        &be,
        [acc, acc],
        res,
        within,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// Whether no point of the cylinder of [`near_pair`] within `d` of `p` lies on the torus,
/// decided exactly. On both, `(rho - R - u)(rho - R + u) = r^2 - rk^2 - h (2 z - h)` with
/// `u = y - 10`; over the box `|x| <= xm`, `|y - 10| <= ym` (where `rho + y >= 16`) the left
/// side is at most `q (q + 2 ym)`, `q = xm^2 / 16` (`rho - y = x^2 / (rho + y)`), and the
/// right side, linear in `z`, is at least its least end over `z` within `d` of `p`'s.
fn no_intersection_near(p: [f64; 3], d: f64, rk: f64, h: f64) -> bool {
    let (xm, ym) = (p[0].abs() + d, (p[1] - 10.0).abs() + d);
    let q = xm * xm / 16.0;
    let lhs = q * (q + 2.0 * ym);
    let target = (2.0 - rk) * (2.0 + rk);
    let f = |z: f64| target - h * (2.0 * z - h);
    let (f0, f1) = (f(p[2] - d), f(p[2] + d));
    let rhs = if f0 * f1 <= 0.0 {
        0.0
    } else {
        f0.abs().min(f1.abs())
    };
    lhs < rhs
}

/// wt-review-1 (PF2676's tube part): a cylinder whose radius or height stands a few
/// roundings off touching its torus (`rk = 2 +- 1e-15 .. 3e-13`, `h = 1.5e-14`) is read as
/// touching within its gap, and its true curves are two loops that avoid the nodes. No
/// point of a branch certified `ToIntersection` may stand farther than its bound from a true
/// intersection (the exact exclusion of [`no_intersection_near`] at every knot and span
/// middle); on main every such pair's crossing loop claimed 26 to 34 points beside the nodes
/// with none within 5e-6. Every curve of such a pair is a contact, each point within its
/// bound of both surfaces; the exact pair keeps its circle as contacts and its loop as
/// crossings.
#[test]
fn a_pair_touching_within_its_gap_certifies_no_crossing_it_does_not_have() {
    let mut cases = vec![(2.0, 0.0, true), (2.0, 1.5e-14, false)];
    for e in [1e-15, 3e-15, 1e-14, 3e-14, 1e-13, 3e-13] {
        cases.extend([(2.0 - e, 0.0, false), (2.0 + e, 0.0, false)]);
    }
    for (rk, h, exact) in cases {
        let t = near_pair(rk, h);
        let (mut contact, mut crossing) = (0, 0);
        for br in &t.branches {
            let c = &br.curve;
            let at = |s: f64| c.point(s, scx_nurbs::Approach::Above).unwrap();
            let pts: Vec<[f64; 3]> = c
                .knots()
                .windows(2)
                .flat_map(|w| [at(w[0]), at(0.5 * (w[0] + w[1]))])
                .collect();
            match br.certificate.curve {
                CurveBound::ToIntersection(d) => {
                    crossing += 1;
                    for p in &pts {
                        assert!(
                            !no_intersection_near(*p, d.mm(), rk, h),
                            "{rk} {h}: {p:?} has no intersection within {d:?}"
                        );
                    }
                }
                CurveBound::ToSurfaces(d) => {
                    contact += 1;
                    for p in &pts {
                        let to_torus = (hypot(hypot(p[0], p[1]) - 10.0, p[2]) - 2.0).abs();
                        let to_cyl = (hypot(p[1] - 10.0, p[2] - h) - rk).abs();
                        assert!(
                            to_torus.max(to_cyl) <= d.mm(),
                            "{rk} {h}: {p:?} {to_torus} {to_cyl} past {d:?}"
                        );
                    }
                }
            }
        }
        if exact {
            assert_eq!((contact, crossing), (3, 4), "{rk} {h}");
        } else {
            assert_eq!(crossing, 0, "{rk} {h}");
            assert!(contact > 0, "{rk} {h}");
        }
    }
}

/// [`turned_pair`]'s frames: the torus (`R = 10`, `r = 2`) and the cylinder of
/// [`near_pair`] with `h = 0`, both turned `th` about `x` (the cylinder's axis), its origin
/// the turned `(-12, 10, 0)`. Rounded, the turned numbers are a hair off the touching pair.
fn turned_frames(th: f64) -> (Frame, Frame) {
    let (s, c) = (scx_num::fmath::sin(th), scx_num::fmath::cos(th));
    let ft = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -s, c), Vec3::X).unwrap();
    let fk = Frame::new(
        Point3::new(-12.0, 10.0 * c, 10.0 * s),
        Vec3::X,
        Vec3::new(0.0, c, s),
    )
    .unwrap();
    (ft, fk)
}

/// `a . b` to within a unit of `2^-100` of its size (each product split exactly, the sum
/// of the six parts read once from an exact expansion).
fn dot_exact(a: [f64; 3], b: [f64; 3]) -> f64 {
    use scx_num::expansion::Expansion as X;
    let s = (0..3).fold(X::default(), |s, i| s.add(&X::of(a[i]).mul(&X::of(b[i]))));
    s.quotient(&X::of(1.0))
}

/// Whether no point of the turned pair's cylinder within `d` of `p` lies on its torus: the
/// exclusion of [`no_intersection_near`] in the torus's own axes (the cylinder along `x`,
/// at `y = c`, `z = h`, `c` and `h` the frames' true values to a few roundings), each
/// coordinate and `| |c| - R |` widened by `slack`, the reading's rounding.
fn no_intersection_near_turned(p: [f64; 3], d: f64, ft: &Frame, fk: &Frame) -> bool {
    let v = |w: Vec3| [w.x, w.y, w.z];
    let unit = |w: [f64; 3]| {
        let l = dot_exact(w, w).sqrt();
        [w[0] / l, w[1] / l, w[2] / l]
    };
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let (zt, zk) = (v(*ft.z()), v(*fk.z()));
    assert_eq!(dot_exact(zt, zk), 0.0, "the turn keeps the axes square");
    let ot = v(ft.origin() - Point3::ORIGIN);
    let (zh, uh) = (unit(zt), unit(cross(zt, zk)));
    let xh = unit(cross(uh, zh));
    let to = |q: [f64; 3], e: [f64; 3]| dot_exact(q, e) - dot_exact(ot, e);
    let ok = v(fk.origin() - Point3::ORIGIN);
    let (c, h) = (to(ok, uh), to(ok, zh));
    let slack = 64.0 * f64::EPSILON * 12.0;
    let (x, y, z) = (to(p, xh), to(p, uh) * c.signum(), to(p, zh));
    let d = d + slack;
    let (xm, ym) = (x.abs() + d, (y - 10.0).abs() + d);
    if y - d < 5.0 {
        return false;
    }
    let q = xm * xm / 10.0;
    let dc = (c.abs() - 10.0).abs() + slack;
    let lhs = (q + dc) * (q + 2.0 * ym + dc);
    let f = |z: f64| -h * (2.0 * z - h);
    let (f0, f1) = (f(z - d), f(z + d));
    let rhs = if f0 * f1 <= 0.0 {
        0.0
    } else {
        f0.abs().min(f1.abs())
    };
    lhs * (1.0 + 1e-12) < rhs * (1.0 - 1e-12)
}

/// PF2817 (wt-review-2): a touching pair turned about the cylinder's axis reads, rounded,
/// as the exact pair at 12 of 24 small turns and at 0.7 rad, its rounded height and tilt
/// zero while the true height is up to `1.4e-16` off: on main 4 branches were certified
/// `ToIntersection` with 50 points that have no intersection within their bound. The exact
/// form is now taken only where exact arithmetic proves the equalities; every branch a
/// turned pair certifies as a crossing has a true intersection within its bound at each
/// knot and span middle, and the unturned pair keeps its circle and loop (3 contacts, 4
/// crossings).
#[test]
fn a_turned_touching_pair_certifies_no_crossing_its_roundings_do_not_have() {
    let angles = (0..24)
        .map(|k| 0.001 + f64::from(k) * 0.000_731)
        .chain([0.123_456, 0.3, 0.7, 1.1, 0.0]);
    let (mut crossed, mut refused) = (0, 0);
    for th in angles {
        let (ft, fk) = turned_frames(th);
        let t = Torus::new(
            ft,
            Length::from_mm(10.0),
            Length::from_mm(2.0),
            Sense::Forward,
        )
        .unwrap();
        let c = Cylinder::new(fk, Length::from_mm(2.0), Sense::Forward).unwrap();
        let (a, b) = (Surface::Torus(t), Surface::Cylinder(c));
        let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
        let within = Length::from_mm(1e-5);
        let acc = Accuracy::new(Length::from_mm(0.0)).unwrap();
        let got = intersect(
            &a,
            &ex(0.0, 0.0, 1.0, 1.0),
            &b,
            &ex(0.0, 0.0, core::f64::consts::TAU * 2.0, 24.0),
            [acc, acc],
            res,
            within,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        let t = match got {
            Ok(t) => t,
            Err(e) => {
                assert!(th != 0.0, "unturned: {e:?}");
                refused += 1;
                continue;
            }
        };
        let (mut contact, mut crossing) = (0, 0);
        for br in &t.branches {
            let c = &br.curve;
            let at = |s: f64| c.point(s, scx_nurbs::Approach::Above).unwrap();
            let pts: Vec<[f64; 3]> = c
                .knots()
                .windows(2)
                .flat_map(|w| [at(w[0]), at(0.5 * (w[0] + w[1]))])
                .collect();
            match br.certificate.curve {
                CurveBound::ToIntersection(d) => {
                    crossing += 1;
                    for p in &pts {
                        assert!(
                            !no_intersection_near_turned(*p, d.mm(), &ft, &fk),
                            "turned {th}: {p:?} has no intersection within {d:?}"
                        );
                    }
                }
                CurveBound::ToSurfaces(_) => contact += 1,
            }
        }
        if th == 0.0 {
            assert_eq!((contact, crossing), (3, 4), "unturned");
        } else if crossing > 0 {
            crossed += 1;
        }
    }
    println!("turned pairs with crossings: {crossed}, refused: {refused}");
}

/// Row PF5329 (a disc's bottom rim rounded, r 1, beside a boss of radius 5 whose foot
/// touches the rim at `(10, 0, 0)`; `scx-blend` `round_into_wall`): the round's tube, of
/// radius 1 about a centre circle of radius 9 at `z = 1`, over its quarter from the bottom
/// face to the side, against the boss's wall carried up, the cylinder of radius 5 about the
/// vertical through `(5, 0)`. The two touch at `(10, 0, 1)`, on the torus's seam, where two
/// branches cross; within the tube's quarter each leaves the node downward, one to each side.
/// With both normals along `x` there, the relative form takes `z` (torus `1 / r = 1`, the
/// cylinder `0`) and `y` (torus `1 / (R + r) = 1 / 10`, the cylinder `1 / 5`): its null
/// directions are `z^2 = (1/5 - 1/10) y^2`, so each branch leaves at `|dz / dy| = sqrt(1/10)`
/// with no part along `x`. The branch on the seam's far side was cut a rounding from the node
/// (a seam node at `(10, 0, 1 - 6e-8)`), where the closed form's height, the square root of
/// a rounding, is off the curve, and its tangent there, the normals' cross product, ran
/// along `y`: its curve's radius fell to nothing at the node (the body check's `Radius`, a slope of
/// `5e-3`). At the node the normals give no direction, so a branch leaves along its first
/// chord (`closed_walk::tangent`), within that span's turn of the null direction (a slope
/// `0.3148` here): the bound is a hundredth.
#[test]
fn a_tube_touching_a_cylinder_on_its_seam_leaves_the_node_along_both_branches() {
    let t = Torus::new(
        Frame::new(Point3::new(0.0, 0.0, 1.0), Vec3::Z, Vec3::X).unwrap(),
        Length::from_mm(9.0),
        Length::from_mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    let k = Cylinder::new(
        Frame::new(Point3::new(5.0, 0.0, -3.0), Vec3::Z, -Vec3::X).unwrap(),
        Length::from_mm(5.0),
        Sense::Forward,
    )
    .unwrap();
    let tube = (Surface::Torus(t), ex(0.0, 0.75, 1.0, 1.0));
    let wall = (Surface::Cylinder(k), ex(0.0, 0.0, 31.41592653589793, 4.0));
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    assert!(scx_ssi::general::in_closed_form(
        &tube.0,
        &tube.1,
        &wall.0,
        &wall.1,
        res,
        Length::from_mm(1e-5)
    ));
    let node = Point3::new(10.0, 0.0, 1.0);
    for (a, b) in [(&tube, &wall), (&wall, &tube)] {
        let got = traced_pair(a, b, 1e-5);
        let at: Vec<usize> = (0..got.nodes.len())
            .filter(|&i| (got.nodes[i].point - node).length() <= 1e-3)
            .collect();
        assert!(
            at.len() == 1 && got.nodes[at[0]].kind == NodeKind::Crossing,
            "{:?}",
            got.nodes
        );
        let mut sides = Vec::new();
        for br in &got.branches {
            let Ends::Open { start, end } = br.ends else {
                continue;
            };
            // The tube's quarter ends on its outer equator, through the node: the branches
            // going up from the node leave it at once, each a piece within the rounding of
            // the node (`2e-13` long), not a branch the boss's wall cuts the round along.
            let d = br.curve.domain();
            if d.max() - d.min() <= 1e-5 {
                continue;
            }
            for (e, s, side) in [
                (start, d.min(), scx_nurbs::Approach::Above),
                (end, d.max(), scx_nurbs::Approach::Below),
            ] {
                if e != End::Node(at[0]) {
                    continue;
                }
                let [p, v] = br.curve.derivs::<2>(s, side).unwrap();
                assert!(
                    (Point3::new(p[0], p[1], p[2]) - node).length() <= 1e-12,
                    "{p:?}"
                );
                let v = Vec3::new(v[0], v[1], v[2]);
                let slope = v.z.abs() / v.y.abs();
                assert!(
                    (slope - 0.1_f64.sqrt()).abs() <= 1e-2 && v.x.abs() <= 1e-3 * v.length(),
                    "leaves along {v:?}"
                );
                // the way it leaves the node: down, to one side
                let away = if e == start { v } else { -v };
                assert!(away.z < 0.0, "leaves along {away:?}");
                sides.push(away.y.signum());
            }
        }
        sides.sort_by(f64::total_cmp);
        assert_eq!(sides, [-1.0, 1.0]);
    }
}
