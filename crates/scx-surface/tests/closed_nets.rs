// Written for solidcorex. Apache-2.0.
//! The exact rational net of a closed analytic kind over its whole box (TP-surface-b E3): the
//! net has the counts of whole turns of quadratic arcs, lies on the kind's own equation, and
//! has the structure a closed surface must have. A seam is two columns (or rows) of
//! control points that are one and the same points; a pole or apex is a whole row collapsed
//! to one point. Which control points coincide is read off the net by position, and
//! compared with the structure the kind's closed form dictates, so an edit that moves a
//! tied group as one keeps the surface closed and a pole a point.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::TAU;

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::NurbsSurface;
use scx_surface::{Cone, Cylinder, Sphere, Torus};

type Groups = Vec<Vec<(usize, usize)>>;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn world() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn whole(u: f64, v0: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(0.0, v0, u, v1).unwrap()
}

fn counts(n: &NurbsSurface<3>) -> (usize, usize) {
    let net = n.points();
    (net.rows().len(), net.row(0).unwrap().len())
}

/// Every point of a 9 by 9 grid of the net's domain meets `on` (the kind's equation) to 1e-9.
fn on_the_surface(n: &NurbsSurface<3>, on: impl Fn(Point3) -> f64) {
    let d = n.domain();
    let (lo, hi) = (d.min(), d.max());
    for i in 0..=8 {
        for j in 0..=8 {
            let uv = Point2::new(
                lo.x + (hi.x - lo.x) * f64::from(i) / 8.0,
                lo.y + (hi.y - lo.y) * f64::from(j) / 8.0,
            );
            let [x, y, z] = n.point(uv.to_array(), [Approach::Above; 2]).unwrap();
            let p = Point3::new(x, y, z);
            assert!(on(p).abs() <= 1e-9, "{p:?} off the surface by {}", on(p));
        }
    }
}

/// The control points that sit at one place (within 1e-9), as groups of `(row, column)` of two
/// or more, each sorted and the groups in order of their first member.
fn tied(n: &NurbsSurface<3>) -> Groups {
    let (nu, nv) = counts(n);
    let at = |i: usize, j: usize| *n.points().get(i, j).unwrap();
    let mut seen = vec![false; nu * nv];
    let mut out: Groups = Vec::new();
    for i in 0..nu {
        for j in 0..nv {
            if seen[i * nv + j] {
                continue;
            }
            let p = at(i, j);
            let mut group = vec![(i, j)];
            for a in 0..nu {
                for b in 0..nv {
                    let q = at(a, b);
                    if (a, b) != (i, j)
                        && !seen[a * nv + b]
                        && (0..3).all(|k| (p[k] - q[k]).abs() <= 1e-9)
                    {
                        group.push((a, b));
                    }
                }
            }
            for &(a, b) in &group {
                seen[a * nv + b] = true;
            }
            if group.len() > 1 {
                group.sort_unstable();
                out.push(group);
            }
        }
    }
    out.sort_unstable();
    out
}

fn sorted(mut g: Groups) -> Groups {
    for x in &mut g {
        x.sort_unstable();
    }
    g.sort_unstable();
    g
}

/// The seam pairs of a surface closed in `u`: the first row with the last, at each column in
/// `js`.
fn u_seam(nu: usize, js: impl Iterator<Item = usize>) -> Groups {
    js.map(|j| vec![(0, j), (nu - 1, j)]).collect()
}

/// A column `j` collapsed to one point: every row.
fn pole_column(nu: usize, j: usize) -> Vec<(usize, usize)> {
    (0..nu).map(|i| (i, j)).collect()
}

fn rational(n: &NurbsSurface<3>) {
    assert!(n.is_rational(), "the exact form of a circle is rational");
}

#[test]
fn a_cylinders_net_closes_in_u_along_its_two_circles() {
    let r = 5.0;
    let c = Cylinder::new(world(), mm(r), Sense::Forward).unwrap();
    let n = c.to_nurbs(&whole(TAU * r, 0.0, 10.0)).unwrap();
    rational(&n);
    // a full turn of four quadratic arcs, the line in v
    let (nu, nv) = counts(&n);
    assert_eq!((nu, nv), (9, 2));
    on_the_surface(&n, |p| p.x.hypot(p.y) - r);
    assert_eq!(tied(&n), sorted(u_seam(nu, 0..nv)));
}

#[test]
fn a_cones_apex_column_is_one_point_and_its_base_closes() {
    let r = 5.0;
    // `fmath`, as the cone has it: the platform's own may differ in the last bit (macOS does)
    let half = fmath::atan(0.5);
    let c = Cone::new(world(), mm(r), half, Sense::Forward).unwrap();
    // The cone's radius is `r` at v = 0 and falls to zero at the apex, v = -r / tan(half).
    let apex = -r / fmath::tan(half);
    let n = c.to_nurbs(&whole(1.0, apex, 0.0)).unwrap();
    rational(&n);
    let (nu, nv) = counts(&n);
    assert_eq!((nu, nv), (9, 2));
    on_the_surface(&n, |p| p.x.hypot(p.y) - r * (1.0 + p.z / apex.abs()).abs());
    // the apex end is one column of the net, the base circle closes on itself
    let apex_col = (0..nv)
        .find(|&j| {
            pole_column(nu, j)
                .iter()
                .all(|&(a, b)| n.points().get(a, b) == n.points().get(0, j))
        })
        .unwrap();
    let base_col = nv - 1 - apex_col;
    let expected = sorted(vec![
        vec![(0, base_col), (nu - 1, base_col)],
        pole_column(nu, apex_col),
    ]);
    assert_eq!(tied(&n), expected);
    // and the apex is the cone's apex
    let p = n.points().get(0, apex_col).unwrap();
    assert!(
        p[0].hypot(p[1]) <= 1e-12 && (p[2] - apex).abs() <= 1e-12,
        "{p:?}"
    );
}

#[test]
fn a_spheres_two_poles_are_each_one_point_and_the_seam_runs_pole_to_pole() {
    let r = 5.0;
    let s = Sphere::new(world(), mm(r), Sense::Forward).unwrap();
    let n = s.to_nurbs(&whole(1.0, 0.0, 1.0)).unwrap();
    rational(&n);
    // a full turn in u, the half circle from pole to pole in v: two quadratic arcs
    let (nu, nv) = counts(&n);
    assert_eq!((nu, nv), (9, 5));
    on_the_surface(&n, |p| p.x.hypot(p.y).hypot(p.z) - r);
    let mut expected = u_seam(nu, 1..nv - 1);
    expected.push(pole_column(nu, 0));
    expected.push(pole_column(nu, nv - 1));
    assert_eq!(tied(&n), sorted(expected));
    // the two collapsed columns are the poles, on the axis
    for j in [0, nv - 1] {
        let p = n.points().get(0, j).unwrap();
        assert!(
            p[0].hypot(p[1]) <= 1e-12 && (p[2].abs() - r).abs() <= 1e-12,
            "{p:?}"
        );
    }
}

#[test]
fn a_torus_is_tied_across_both_seams_and_its_four_corners_are_one_point() {
    let t = Torus::new(world(), mm(10.0), mm(3.0), Sense::Forward).unwrap();
    let n = t.to_nurbs(&whole(1.0, 0.0, 1.0)).unwrap();
    rational(&n);
    let (nu, nv) = counts(&n);
    assert_eq!((nu, nv), (9, 9));
    on_the_surface(&n, |p| (p.x.hypot(p.y) - 10.0).hypot(p.z) - 3.0);
    // The four corners are one point of both seams; every other boundary point has one twin.
    let mut expected = vec![vec![(0, 0), (nu - 1, 0), (0, nv - 1), (nu - 1, nv - 1)]];
    expected.extend(u_seam(nu, 1..nv - 1));
    expected.extend((1..nu - 1).map(|i| vec![(i, 0), (i, nv - 1)]));
    assert_eq!(tied(&n), sorted(expected));
}

/// A closed net read over a window a whole turn past its domain (a face whose pcurves run on
/// across the seam): the restriction is the domain's own piece moved by the period, on the
/// window's ends exactly, with the same points (row PF935). A window across the seam is
/// still refused.
#[test]
fn a_closed_net_restricts_to_a_window_a_turn_past_its_domain_or_across_its_seam() {
    use scx_nurbs_surface::ParamAxis;
    use std::sync::Arc;
    let r = 5.0;
    let p = TAU * r;
    let c = Cylinder::new(world(), mm(r), Sense::Forward).unwrap();
    let n = c
        .to_nurbs(&whole(p, 0.0, 10.0))
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap();
    let s = scx_surface::Surface::Nurbs(Arc::new(n.clone()));
    let at = |n: &NurbsSurface<3>, u: f64, v: f64| {
        n.point([u, v], [Approach::Above, Approach::Above]).unwrap()
    };
    for (lo, hi) in [
        (-3.0, -1.0),
        (-p, -p + 2.0),
        (p + 1.0, p + 4.0),
        (-5.0, 0.0),
    ] {
        let w = Extent2d::from_bounds(lo, 2.0, hi, 7.0).unwrap();
        let piece = s.to_nurbs(&w).unwrap();
        assert_eq!(piece.domain(), w, "window {lo}..{hi}");
        let turn = ((lo / p).floor()) * p;
        for k in 0..=4 {
            let u = lo + (hi - lo) * f64::from(k) / 4.0;
            let (a, b) = (at(&piece, u, 4.0), at(&n, u - turn, 4.0));
            for i in 0..3 {
                assert!(
                    (a[i] - b[i]).abs() < 1e-9,
                    "window {lo}..{hi} at {u}: {a:?} {b:?}"
                );
            }
        }
    }
    // A window across the seam (row PF1267) is the two restrictions each side joined at
    // the seam: the net at every uv, within the pin's G0 closure gap.
    for (lo, hi) in [(-1.0, 1.0), (p - 2.0, p + 3.0), (-p - 1.0, -p + 0.5)] {
        let w = Extent2d::from_bounds(lo, 2.0, hi, 7.0).unwrap();
        let piece = s.to_nurbs(&w).unwrap();
        assert_eq!(piece.domain(), w, "window {lo}..{hi}");
        for k in 0..=8 {
            let u = lo + (hi - lo) * f64::from(k) / 8.0;
            let turn = ((u / p).floor()) * p;
            let (a, b) = (at(&piece, u, 4.0), at(&n, u - turn, 4.0));
            for i in 0..3 {
                assert!(
                    (a[i] - b[i]).abs() < 1e-9,
                    "window {lo}..{hi} at {u}: {a:?} {b:?}"
                );
            }
        }
    }
    // Over more turns than a face's box has: refused.
    let many = Extent2d::from_bounds(-1.0, 2.0, 20.0 * p, 7.0).unwrap();
    assert!(s.to_nurbs(&many).is_err());
    // A net with no period is refused past its domain as before.
    let open = scx_surface::Surface::Nurbs(Arc::new(c.to_nurbs(&whole(p, 0.0, 10.0)).unwrap()));
    assert!(
        open.to_nurbs(&Extent2d::from_bounds(-3.0, 2.0, -1.0, 7.0).unwrap())
            .is_err()
    );
}

/// Row PF5973: the face of a ring that runs round past its net's seams has a box across the ends of
/// both directions, or across two ends of one, or past an end by a rounding alone. The net over
/// each is the ring at every uv: the box of a slit ring's face, from the case that found it, among
/// them.
#[test]
fn a_ring_s_net_restricts_to_a_window_across_both_its_seams() {
    use scx_nurbs_surface::ParamAxis;
    use std::sync::Arc;
    let ring = scx_surface::Torus::new(world(), mm(35.0), mm(10.0), Sense::Forward).unwrap();
    let whole = scx_surface::Surface::Torus(ring);
    let d = whole.domain();
    let (pu, pv) = (d.u.period().unwrap(), d.v.period().unwrap());
    let net = whole
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, pu, pv).unwrap())
        .unwrap();
    let net = net.with_period(ParamAxis::U).unwrap();
    let s = scx_surface::Surface::Nurbs(Arc::new(net.with_period(ParamAxis::V).unwrap()));
    let above = [Approach::Above, Approach::Above];
    for [u0, v0, u1, v1] in [
        [-0.02, 0.1, 0.52, 1.146],
        [-0.02, -3.5e-16, 0.52, 1.146],
        [-0.1, -0.1, 1.1, 1.1],
        [0.2, -0.3, 0.4, 2.2],
        [0.2, 1.0 - 1e-16, 0.4, 1.5],
    ] {
        let w = Extent2d::from_bounds(u0 * pu, v0 * pv, u1 * pu, v1 * pv).unwrap();
        let piece = s.to_nurbs(&w).unwrap();
        assert_eq!(piece.domain(), w);
        for i in 0..=24 {
            for j in 0..=24 {
                let at = |lo: f64, hi: f64, k: i32| (lo + (hi - lo) * f64::from(k) / 24.0).min(hi);
                let (u, v) = (at(w.x_min(), w.x_max(), i), at(w.y_min(), w.y_max(), j));
                let p = piece.point([u, v], above).unwrap();
                let q = s.point(scx_num::vector2d::Point2::new(u, v));
                let off = (Point3::new(p[0], p[1], p[2]) - q).length();
                assert!(off < 1e-9, "{off} at {u}, {v} of {w:?}");
            }
        }
    }
}

/// Review chart-review-4 F3: over a range past a periodic net's period, the first-order
/// enclosure holds the surface there (the net a whole turn back), as its box does, not the
/// end span's polynomial read on past the period's end (a quadratic arc read past its end
/// stays on the circle, but at other angles than the next turn's first arc).
#[test]
fn a_closed_nets_jets_past_its_period_hold_the_surface_a_turn_back() {
    use scx_nurbs_surface::ParamAxis;
    use std::sync::Arc;
    let r = 5.0;
    let p = TAU * r;
    let c = Cylinder::new(world(), mm(r), Sense::Forward).unwrap();
    let n = c
        .to_nurbs(&whole(p, 0.0, 10.0))
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap();
    let s = scx_surface::Surface::Nurbs(Arc::new(n.clone()));
    let holds = |x: scx_num::interval::Ivl, y: f64| x.lo <= y && y <= x.hi;
    for (lo, hi) in [(p + 1.0, p + 3.0), (-3.0, -1.0), (p - 1.0, p + 2.0)] {
        let w = Extent2d::from_bounds(lo, 2.0, hi, 7.0).unwrap();
        let j = s.jet1_over(w).unwrap();
        let b = s.box_over(w).unwrap();
        for k in 0..=8 {
            let u = lo + (hi - lo) * f64::from(k) / 8.0;
            let turn = ((u / p).floor()) * p;
            let a = n
                .point([u - turn, 4.0], [Approach::Above, Approach::Above])
                .unwrap();
            assert!(
                holds(j.p.x, a[0]) && holds(j.p.y, a[1]) && holds(j.p.z, a[2]),
                "jet at {u} in {lo}..{hi}: {a:?} {:?}",
                j.p
            );
            assert!(
                b.contains_point(Point3::new(a[0], a[1], a[2]), 0.0),
                "box at {u}"
            );
        }
    }
}
