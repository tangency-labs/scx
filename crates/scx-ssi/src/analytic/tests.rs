// Written for solidcorex. Apache-2.0.
//! Unit tests: the pair dispatch and the clipping's spans. The sections themselves are
//! checked against the exact sections in `tests/plane_sections.rs`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{
    Closed, Cylinder, Plane, Procedural, Screw, Sphere, Surface, Sweep, Torus, pcurve_of,
};

use super::{Intersection, intersect};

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

fn acc() -> [Accuracy; 2] {
    let a = Accuracy::new(Length::from_mm(1e-9)).unwrap();
    [a, a]
}

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-9)).unwrap()
}

fn square(h: f64) -> Extent2d {
    Extent2d::from_bounds(-h, -h, h, h).unwrap()
}

fn cylinder() -> (Surface, Extent2d) {
    let c = Cylinder::new(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    (
        Surface::Cylinder(c),
        Extent2d::from_bounds(0.0, -2.0, TAU, 2.0).unwrap(),
    )
}

fn tilted() -> (Surface, Extent2d) {
    let p = Plane::new(frame([0.0; 3], [0.3, 0.0, 1.0], [1.0, 0.0, -0.3]));
    (Surface::Plane(p), square(10.0))
}

fn curves(r: &Closed<Intersection>) -> &[super::IntersectionCurve] {
    match r.as_solved() {
        Some(Intersection::Pieces { curves, .. }) => curves,
        other => panic!("{other:?}"),
    }
}

/// The plane second or first: the same curve, run the other way (along `n_a x n_b`).
#[test]
fn order_reverses_direction() {
    let ((c, ce), (p, pe)) = (cylinder(), tilted());
    let ab = intersect(&c, &ce, &p, &pe, acc(), res());
    let ba = intersect(&p, &pe, &c, &ce, acc(), res());
    let (x, y) = (curves(&ab), curves(&ba));
    assert_eq!((x.len(), y.len()), (1, 1));
    let (x, y) = (&x[0], &y[0]);
    let mid = |c: &super::IntersectionCurve| 0.5 * (c.span.min() + c.span.max());
    let (tx, ty) = (mid(x), mid(y));
    let h = 1e-6;
    let dx = x.curve.point(tx + h) - x.curve.point(tx - h);
    let dy = y.curve.point(ty + h) - y.curve.point(ty - h);
    // Both whole ellipses; their tangents at the same point oppose.
    let q = x.curve.point(tx);
    let mut best = (f64::INFINITY, 0.0);
    for i in 0..4096 {
        let t = TAU * f64::from(i) / 4096.0;
        let d = y.curve.point(t).distance(q);
        if d < best.0 {
            best = (d, t);
        }
    }
    let dy_at = y.curve.point(best.1 + h) - y.curve.point(best.1 - h);
    assert!(dx.dot(dy_at) < 0.0, "{dx:?} {dy:?} {dy_at:?}");
}

/// The overlap's pieces as sets of vertex pairs, `(on_a, on_b)`, rounded to `1e-12`.
fn pairs(got: &Closed<Intersection>) -> Vec<Vec<[i64; 4]>> {
    let Closed::Solved(Intersection::Coincident(pieces)) = got else {
        panic!("not coincident: {got:?}");
    };
    let r = |x: f64| (x * 1e12).round() as i64;
    pieces
        .iter()
        .map(|o| {
            assert_eq!(o.on_a.len(), o.on_b.len());
            let mut v: Vec<[i64; 4]> = o
                .on_a
                .iter()
                .zip(&o.on_b)
                .map(|(a, b)| [r(a.x), r(a.y), r(b.x), r(b.y)])
                .collect();
            v.sort_unstable();
            v
        })
        .collect()
}

fn flip(p: &[Vec<[i64; 4]>]) -> Vec<Vec<[i64; 4]>> {
    p.iter()
        .map(|v| {
            let mut w: Vec<[i64; 4]> = v.iter().map(|&[a, b, c, d]| [c, d, a, b]).collect();
            w.sort_unstable();
            w
        })
        .collect()
}

/// Two planes over the same place, either way round: coincident, the overlap the smaller
/// square's in each plane's uv, its pieces swapped with the order asked.
#[test]
fn coincident_overlap_follows_order() {
    let a = Surface::Plane(Plane::new(frame(
        [0.0; 3],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
    )));
    // u along world y, v along world x less a half.
    let b = Surface::Plane(Plane::new(frame(
        [0.5, 0.0, 0.0],
        [0.0, 0.0, -1.0],
        [0.0, 1.0, 0.0],
    )));
    let (ae, be) = (square(1.0), square(2.0));
    let fwd = pairs(&intersect(&a, &ae, &b, &be, acc(), res()));
    let r = |x: f64| (x * 1e12).round() as i64;
    let mut want: Vec<[i64; 4]> = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)]
        .iter()
        .map(|&(x, y): &(f64, f64)| [r(x), r(y), r(y), r(x - 0.5)])
        .collect();
    want.sort_unstable();
    assert_eq!(fwd, vec![want]);
    assert_eq!(
        pairs(&intersect(&b, &be, &a, &ae, acc(), res())),
        flip(&fwd)
    );
}

/// A square and the same square turned an eighth of a turn: an octagon, each vertex on
/// both squares' edges.
#[test]
fn coincident_planes_turned_give_an_octagon() {
    let a = Surface::Plane(Plane::new(frame(
        [0.0; 3],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
    )));
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let b = Surface::Plane(Plane::new(frame([0.0; 3], [0.0, 0.0, 1.0], [h, h, 0.0])));
    let e = square(1.0);
    let Closed::Solved(Intersection::Coincident(p)) = intersect(&a, &e, &b, &e, acc(), res())
    else {
        panic!()
    };
    assert_eq!(p.len(), 1);
    assert_eq!(p[0].on_a.len(), 8, "{p:?}");
    for (q, w) in p[0].on_a.iter().zip(&p[0].on_b) {
        let edge = |x: f64, y: f64| (x.abs().max(y.abs()) - 1.0).abs() <= 1e-12;
        assert!(edge(q.x, q.y) && edge(w.x, w.y), "{q:?} {w:?}");
        assert!((fmath::hypot(q.x, q.y) - fmath::hypot(w.x, w.y)).abs() <= 1e-12);
    }
}

/// Coincident planes whose squares share an edge (within the tolerance): a piece of no
/// width along it; a little further apart: empty.
#[test]
fn coincident_planes_touching_and_apart() {
    let a = Surface::Plane(Plane::new(frame(
        [0.0; 3],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
    )));
    let at = |x: f64| {
        Surface::Plane(Plane::new(frame(
            [x, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
        )))
    };
    let e = square(1.0);
    let Closed::Solved(Intersection::Coincident(p)) =
        intersect(&a, &e, &at(2.0 + 5e-10), &e, acc(), res())
    else {
        panic!()
    };
    assert_eq!(p.len(), 1);
    assert!(p[0].on_a.iter().all(|q| q.x == 1.0), "{p:?}");
    assert!(p[0].on_b.iter().all(|q| q.x == -1.0), "{p:?}");
    assert_eq!(
        intersect(&a, &e, &at(2.0 + 1e-6), &e, acc(), res()),
        Closed::Solved(Intersection::Empty)
    );
}

/// Curved pairs off one axis are not solved here yet: a sphere whose centre is off the
/// cylinder's axis.
#[test]
fn other_pairs_are_general() {
    let (c, ce) = cylinder();
    let s = Surface::Sphere(
        Sphere::new(
            frame([0.5, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            Length::from_mm(2.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    assert!(intersect(&c, &ce, &s, &se, acc(), res()).is_general());
}

/// A circle clipped across the turn's start merges into one span that passes `2 pi`.
#[test]
fn span_merges_across_turn_start() {
    let (c, _) = cylinder();
    // A plane square to the axis over x in [0.5, 2]: the arc about the x axis, where the
    // turn starts.
    let ce = Extent2d::from_bounds(0.0, -2.0, TAU, 2.0).unwrap();
    let p = Surface::Plane(Plane::new(frame(
        [0.0; 3],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
    )));
    let pe = Extent2d::from_bounds(0.5, -2.0, 2.0, 2.0).unwrap();
    let r = intersect(&c, &ce, &p, &pe, acc(), res());
    let x = curves(&r);
    assert_eq!(x.len(), 1, "{x:?}");
    let span = x[0].span;
    // The arc x >= 0.5 is |angle| <= pi / 3, one span from 5 pi / 3 to 7 pi / 3 or its
    // reverse.
    assert!(
        (span.max() - span.min() - 2.0 * PI / 3.0).abs() < 1e-9,
        "{span:?}"
    );
    assert!(span.min() >= 0.0 && span.min() < TAU);
    assert!(x[0].curve.point(0.5 * (span.min() + span.max())).x > 0.99);
}

/// The uv seam: a piece's curve over its span has its pcurve from `pcurve_of` on both
/// surfaces (a square cut of a cylinder is a parallel).
#[test]
fn pieces_take_their_pcurves() {
    let (c, ce) = cylinder();
    let p = Surface::Plane(Plane::new(frame(
        [0.0, 0.0, 0.5],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
    )));
    let pe = square(2.0);
    let r = intersect(&c, &ce, &p, &pe, acc(), res());
    let x = curves(&r);
    assert_eq!(x.len(), 1, "{x:?}");
    let tol = Resolution::new(Length::from_mm(2e-9)).unwrap();
    for s in [&c, &p] {
        assert!(pcurve_of(&x[0].curve, s, x[0].span, tol).is_ok());
    }
}

/// A screw wall: the flank from radius 4 to 4.4 at height 0.5, three turns at pitch 1 about
/// `z`, at a resolution of `1e-5`; and a cylinder about `z` of radius `r` and height 6,
/// offset `off` along `x`.
fn flank_and_rod(r: f64, off: f64) -> [(Surface, Extent2d); 2] {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let turn = Extent1d::new(0.0, 3.0 * TAU).unwrap();
    let m = Screw::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        1.0,
        turn,
        None,
        res,
    )
    .unwrap();
    let flank = Line::new(Point3::new(4.0, 0.0, 0.5), Vec3::new(0.4, 0.0, 0.0)).unwrap();
    let range = Extent1d::new(0.0, 1.0).unwrap();
    let sweep = Sweep::new(&Curve::Line(flank), range, m).unwrap();
    let wall = Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()));
    let we = Extent2d::from_bounds(0.0, 0.0, 3.0 * TAU, 1.0).unwrap();
    let c = Cylinder::new(
        frame([off, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    let ce = Extent2d::from_bounds(0.0, 0.0, TAU * r, 6.0).unwrap();
    [(wall, we), (Surface::Cylinder(c), ce)]
}

fn coarse() -> [Accuracy; 2] {
    let a = Accuracy::new(Length::from_mm(1e-5)).unwrap();
    [a, a]
}

/// PF19-a4 (#23611): a screw wall and a cylinder on its axis meet along the wall's row
/// through the profile's point at the radius, an exact helix: every point at the radius to
/// rounding, climbing one pitch a turn from the flank's height (within the net's lift
/// bound), over the whole three turns, along `n_wall x n_cyl`; the pair swapped gives the
/// curve run the other way. Off the axis the pair is the general intersector's (past the
/// flank it meets nowhere, PF1572: `a_screw_wall_clear_of_a_coaxial_cylinder_meets_it_nowhere`).
#[test]
fn a_screw_wall_meets_a_coaxial_cylinder_along_a_helix() {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let [(w, we), (c, ce)] = flank_and_rod(4.2, 0.0);
    let ahead = |a: &Surface, ae: &Extent2d, b: &Surface, be: &Extent2d| {
        let r = intersect(a, ae, b, be, coarse(), res);
        let x = curves(&r);
        assert_eq!(x.len(), 1, "{x:?}");
        let (curve, span) = (&x[0].curve, x[0].span);
        assert!((span.length() - 3.0 * TAU).abs() < 1e-12, "{span:?}");
        let mut last = None;
        for i in 0..=48 {
            let t = span.min() + span.length() * f64::from(i) / 48.0;
            let p = curve.point(t);
            let rho = fmath::hypot(p.x, p.y);
            assert!((rho - 4.2).abs() < 1e-12, "radius {rho}");
            let turn = fmath::atan2(p.y, p.x) / TAU;
            let d = (p.z - 0.5 - turn).rem_euclid(1.0);
            assert!(d.min(1.0 - d) < 1e-5, "pitch: {d} at {t}");
            if let Some(z) = last {
                let step: f64 = p.z - z;
                assert!(step.abs() > 0.0, "height stalls at {t}");
            }
            last = Some(p.z);
        }
        // The direction: the wall's normal across the cylinder's, at the middle.
        let mid = span.min() + 0.5 * span.length();
        let p = curve.point(mid);
        let ahead = curve.point(mid + 1e-6) - p;
        let n_c = Vec3::new(p.x, p.y, 0.0);
        let Surface::Procedural(wp) = &w else {
            panic!()
        };
        let uv = Point2::new(fmath::atan2(p.y, p.x).rem_euclid(TAU), 0.5);
        let n_w = wp
            .normal(uv, [scx_nurbs::Approach::Above; 2])
            .unwrap()
            .as_vec();
        (ahead, n_w.cross(n_c))
    };
    let (t, along) = ahead(&w, &we, &c, &ce);
    assert!(t.dot(along) > 0.0);
    let (t, along) = ahead(&c, &ce, &w, &we);
    assert!(t.dot(along) < 0.0);
    // The rows pcurve on the wall as lines, either way round.
    for (a, ae, b, be) in [(&w, &we, &c, &ce), (&c, &ce, &w, &we)] {
        let r = intersect(a, ae, b, be, coarse(), res);
        let x = curves(&r);
        assert!(pcurve_of(&x[0].curve, &w, x[0].span, res).is_ok());
        assert!(pcurve_of(&x[0].curve, &c, x[0].span, res).is_ok());
    }
    // Off the axis by a thousandth: not the helices' route but the net section's (PF2651),
    // one curve over the three turns, from the inner row inside the rod to the outer outside.
    let [(w, we), (c, ce)] = flank_and_rod(4.2, 1e-3);
    let r = intersect(&w, &we, &c, &ce, coarse(), res);
    assert_eq!(curves(&r).len(), 1, "{r:?}");
}

/// A screw wall of `profile` over `[0, 2]` (a two-span polyline, knots `0, 1, 2`), three turns
/// at pitch 1 about `z`, at a resolution of `1e-5`; and a cylinder about `z` of radius `r`
/// and height 6 whose face turns `part` of a whole turn from its frame's `x`.
fn polyline_and_rod(profile: [[f64; 3]; 3], r: f64, part: f64) -> [(Surface, Extent2d); 2] {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let turn = Extent1d::new(0.0, 3.0 * TAU).unwrap();
    let m = Screw::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        1.0,
        turn,
        None,
        res,
    )
    .unwrap();
    let knots = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
    let net = scx_nurbs::NurbsCurve::new(knots, profile.to_vec(), None).unwrap();
    let range = Extent1d::new(0.0, 2.0).unwrap();
    let sweep = Sweep::new(&Curve::Nurbs(Arc::new(net)), range, m).unwrap();
    let wall = Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()));
    let we = Extent2d::from_bounds(0.0, 0.0, 3.0 * TAU, 2.0).unwrap();
    let c = Cylinder::new(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    let ce = Extent2d::from_bounds(0.0, 0.0, part * TAU * r, 6.0).unwrap();
    [(wall, we), (Surface::Cylinder(c), ce)]
}

/// PF1572: a screw wall clear of a coaxial cylinder by more than the tolerance meets it
/// nowhere, from the profile's least and greatest distance from the axis over the face, in
/// closed form (it was the general intersector's, which refuses a procedural face).
#[test]
fn a_screw_wall_clear_of_a_coaxial_cylinder_meets_it_nowhere() {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    for r in [4.6, 3.0, 4.401] {
        let [(w, we), (c, ce)] = flank_and_rod(r, 0.0);
        for (a, ae, b, be) in [(&w, &we, &c, &ce), (&c, &ce, &w, &we)] {
            let x = intersect(a, ae, b, be, coarse(), res);
            assert_eq!(x, Closed::Solved(Intersection::Empty), "{r}");
        }
    }
}

/// PF1572: the profile's end on the radius is the face's side: the wall meets the cylinder
/// along that end's helix, over the whole three turns, as a crossing inside the flank is.
#[test]
fn a_screw_wall_ending_on_a_coaxial_cylinder_meets_it_along_its_side() {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    for r in [4.0, 4.4, 4.4 + 5e-6] {
        let [(w, we), (c, ce)] = flank_and_rod(r, 0.0);
        let x = intersect(&w, &we, &c, &ce, coarse(), res);
        let x = curves(&x);
        assert_eq!(x.len(), 1, "{r}: {x:?}");
        assert!(
            (x[0].span.length() - 3.0 * TAU).abs() < 1e-12,
            "{:?}",
            x[0].span
        );
        let p = x[0].curve.point(x[0].span.min() + 0.3 * x[0].span.length());
        let rho = fmath::hypot(p.x, p.y);
        assert!((rho - r.min(4.4)).abs() < 1e-12, "{r}: radius {rho}");
    }
}

/// PF1572: a cylinder face short of a whole turn keeps each helix's stretch within its
/// angles: a quarter turn of the rod at 4.2 holds three quarter-turn pieces of the helix,
/// every point inside the quarter.
#[test]
fn a_part_turn_cylinder_face_keeps_the_helix_within_its_angles() {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let flank = [[4.0, 0.0, 0.5], [4.2 - 0.1, 0.0, 0.5], [4.4, 0.0, 0.5]];
    let [(w, we), (c, ce)] = polyline_and_rod(flank, 4.2, 0.25);
    for (a, ae, b, be) in [(&w, &we, &c, &ce), (&c, &ce, &w, &we)] {
        let x = intersect(a, ae, b, be, coarse(), res);
        let x = curves(&x);
        assert_eq!(x.len(), 3, "{x:?}");
        for piece in x {
            for i in 0..=16 {
                let t = piece.span.min() + piece.span.length() * f64::from(i) / 16.0;
                let p = piece.curve.point(t);
                let angle = fmath::atan2(p.y, p.x);
                assert!((-1e-9..=0.5 * PI + 1e-9).contains(&angle), "{angle} at {t}");
                assert!((fmath::hypot(p.x, p.y) - 4.2).abs() < 1e-12);
            }
            let ends = [piece.span.min(), piece.span.max()].map(|t| piece.curve.point(t));
            let turned = fmath::atan2(ends[1].y, ends[1].x) - fmath::atan2(ends[0].y, ends[0].x);
            assert!((turned.abs() - 0.5 * PI).abs() < 1e-9, "{turned}");
        }
    }
}

/// PF1572: a profile vertex on the radius between two spans going through it is a crossing
/// there; two spans that come to the radius and go back (a crease of the wall touching the
/// cylinder) are the general intersector's.
#[test]
fn a_profile_vertex_on_the_radius_crosses_through_or_goes_the_general_way() {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let through = [[3.8, 0.0, 0.5], [4.2, 0.0, 0.6], [4.6, 0.0, 0.5]];
    let [(w, we), (c, ce)] = polyline_and_rod(through, 4.2, 1.0);
    let x = intersect(&w, &we, &c, &ce, coarse(), res);
    let x = curves(&x);
    assert_eq!(x.len(), 1, "{x:?}");
    assert_eq!(x[0].contact, super::Contact::Transversal);
    let p = x[0].curve.point(x[0].span.min());
    assert!((fmath::hypot(p.x, p.y) - 4.2).abs() < 1e-12);
    let back = [[3.8, 0.0, 0.5], [4.2, 0.0, 0.6], [3.8, 0.0, 0.7]];
    let [(w, we), (c, ce)] = polyline_and_rod(back, 4.2, 1.0);
    assert_eq!(intersect(&w, &we, &c, &ce, coarse(), res), Closed::General);
}

/// A screw (pitch 1, three turns about z) of a degree-2 NURBS profile on the knots
/// `0, 0, 0, 1, 1, 2, 2, 2`, its face over the profile's `[v0, v1]`, and the whole cylinder
/// of radius 2 about z over heights `[0, 6]` (row PF5345).
fn quadratic_and_rod(profile: [[f64; 3]; 5], [v0, v1]: [f64; 2]) -> [(Surface, Extent2d); 2] {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let turn = Extent1d::new(0.0, 3.0 * TAU).unwrap();
    let m = Screw::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        1.0,
        turn,
        None,
        res,
    )
    .unwrap();
    let knots =
        scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
    let net = scx_nurbs::NurbsCurve::new(knots, profile.to_vec(), None).unwrap();
    let range = Extent1d::new(0.0, 2.0).unwrap();
    let sweep = Sweep::new(&Curve::Nurbs(Arc::new(net)), range, m).unwrap();
    let wall = Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()));
    let we = Extent2d::from_bounds(0.0, v0, 3.0 * TAU, v1).unwrap();
    let c = Cylinder::new(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    let ce = Extent2d::from_bounds(0.0, 0.0, TAU * 2.0, 6.0).unwrap();
    [(wall, we), (Surface::Cylinder(c), ce)]
}

/// Both orders of a pair: the wall first, then the cylinder first.
fn both_ways([(w, we), (c, ce)]: &[(Surface, Extent2d); 2]) -> [Closed<Intersection>; 2] {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    [
        intersect(w, we, c, ce, coarse(), res),
        intersect(c, ce, w, we, coarse(), res),
    ]
}

/// One helix at radius 2 over the three turns, starting at height `z` (row PF5345).
fn one_helix_at(x: &Closed<Intersection>, z: f64) {
    let x = curves(x);
    assert_eq!(x.len(), 1, "{x:?}");
    assert!(
        (x[0].span.length() - 3.0 * TAU).abs() < 1e-9,
        "{:?}",
        x[0].span
    );
    let ends = [x[0].span.min(), x[0].span.max()].map(|t| x[0].curve.point(t));
    let mut zs = ends.map(|p| p.z);
    zs.sort_by(f64::total_cmp);
    assert!(
        (zs[0] - z).abs() < 1e-9 && (zs[1] - z - 3.0).abs() < 1e-9,
        "{zs:?}"
    );
    for i in 0..=16 {
        let p = x[0]
            .curve
            .point(x[0].span.min() + x[0].span.length() * f64::from(i) / 16.0);
        assert!((fmath::hypot(p.x, p.y) - 2.0).abs() < 1e-12, "{p:?}");
    }
}

/// PF5345 (t2's reproducer on PF5320): a degree-2 profile whose first span lies on the
/// radius (x = 2 for v in [0, 1]) and whose second span leaves it at v = 1. The wall meets the
/// cylinder over a whole band, not along the helix at v = 1 only: the closed form declines in
/// both orders and the pair is the general intersector's. Was one helix from z 0.5 to 3.5.
#[test]
fn a_quadratic_profile_with_a_span_on_the_radius_goes_the_general_way() {
    let mixed = [
        [2.0, 0.0, 0.0],
        [2.0, 0.0, 0.25],
        [2.0, 0.0, 0.5],
        [2.75, 0.0, 0.75],
        [3.0, 0.0, 1.0],
    ];
    for x in both_ways(&quadratic_and_rod(mixed, [0.0, 2.0])) {
        assert_eq!(x, Closed::General);
    }
    // The coincident span alone, wholly or in part: a band, the general way's too.
    for window in [[0.0, 1.0], [0.0, 0.9], [0.2, 1.5]] {
        for x in both_ways(&quadratic_and_rod(mixed, window)) {
            assert_eq!(x, Closed::General, "{window:?}");
        }
    }
    // A profile on the radius throughout: a band over the whole face.
    let on = [
        [2.0, 0.0, 0.0],
        [2.0, 0.0, 0.25],
        [2.0, 0.0, 0.5],
        [2.0, 0.0, 0.75],
        [2.0, 0.0, 1.0],
    ];
    for x in both_ways(&quadratic_and_rod(on, [0.0, 2.0])) {
        assert_eq!(x, Closed::General);
    }
}

/// PF5345: windows of the same profile that exclude the band. Over v in [1.2, 2] the profile
/// stands off the radius (x from 2.27 to 3, the hull of that part from 2.27): they meet
/// nowhere. Over [1, 2] the face ends on the radius at v = 1: they meet along that side's
/// helix (height 0.5 to 3.5).
#[test]
fn a_quadratic_profile_window_past_its_span_on_the_radius_is_closed_form() {
    let mixed = [
        [2.0, 0.0, 0.0],
        [2.0, 0.0, 0.25],
        [2.0, 0.0, 0.5],
        [2.75, 0.0, 0.75],
        [3.0, 0.0, 1.0],
    ];
    for x in both_ways(&quadratic_and_rod(mixed, [1.2, 2.0])) {
        assert_eq!(x, Closed::Solved(Intersection::Empty));
    }
    for x in both_ways(&quadratic_and_rod(mixed, [1.0, 2.0])) {
        one_helix_at(&x, 0.5);
    }
}

/// PF5345: a degree-2 profile crossing the radius through its break (x 1.5 to 2.5, at x = 2,
/// z = 0.5 on v = 1, tangent continuous there) meets the cylinder along one helix, from both
/// spans' sides alike, in both orders.
#[test]
fn a_quadratic_profile_crossing_at_its_break_meets_the_cylinder_along_one_helix() {
    let through = [
        [1.5, 0.0, 0.0],
        [1.6, 0.0, 0.3],
        [2.0, 0.0, 0.5],
        [2.4, 0.0, 0.7],
        [2.5, 0.0, 1.0],
    ];
    for x in both_ways(&quadratic_and_rod(through, [0.0, 2.0])) {
        one_helix_at(&x, 0.5);
    }
}

/// Two patches of one NURBS net (equal nets, not one object) are one surface over the
/// rectangle of uv both extents reach, alike in both uv (row PF935, the pin's first test in
/// `base_coincidence_check`). Patches that only touch, and patches of two nets that are not
/// extrusions along one line, are left to the general method; two round walls about one axis, 1
/// apart, are such extrusions and proved apart (row PF7702).
#[test]
fn patches_of_one_net_are_coincident_over_the_rectangle_both_reach() {
    let (c, _) = cylinder();
    let net = |s: &Surface| {
        let whole = Extent2d::from_bounds(0.0, -2.0, PI, 2.0).unwrap();
        Surface::Nurbs(Arc::new(s.to_nurbs(&whole).unwrap()))
    };
    let (a, b) = (net(&c), net(&c));
    let ae = Extent2d::from_bounds(0.0, -2.0, 2.0, 1.0).unwrap();
    let be = Extent2d::from_bounds(1.0, -1.0, 3.0, 2.0).unwrap();
    let rect = vec![
        Point2::new(1.0, -1.0),
        Point2::new(2.0, -1.0),
        Point2::new(2.0, 1.0),
        Point2::new(1.0, 1.0),
    ];
    for (x, xe, y, ye) in [(&a, &ae, &b, &be), (&b, &be, &a, &ae)] {
        match intersect(x, xe, y, ye, acc(), res()) {
            Closed::Solved(Intersection::Coincident(pieces)) => {
                assert_eq!(pieces.len(), 1);
                assert_eq!(pieces[0].on_a, rect);
                assert_eq!(pieces[0].on_b, rect);
            }
            other => panic!("{other:?}"),
        }
    }
    let beside = Extent2d::from_bounds(2.0, -2.0, 3.0, 1.0).unwrap();
    assert!(matches!(
        intersect(&a, &ae, &b, &beside, acc(), res()),
        Closed::General
    ));
    let wider = |f| {
        let c = Cylinder::new(f, Length::from_mm(2.0), Sense::Forward).unwrap();
        net(&Surface::Cylinder(c))
    };
    let leaning = wider(frame([0.0; 3], [0.3, 0.0, 1.0], [1.0, 0.0, -0.3]));
    assert!(matches!(
        intersect(&a, &ae, &leaning, &be, acc(), res()),
        Closed::General
    ));
    let around = wider(frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    assert!(matches!(
        intersect(&a, &ae, &around, &be, acc(), res()),
        Closed::Solved(Intersection::Empty)
    ));
}

/// On a net with a period the patches' extents may stand a turn apart: the rectangle they share
/// is found a turn over, in each surface's own uv (row PF935).
#[test]
fn patches_of_one_periodic_net_share_the_rectangle_a_turn_over() {
    let (c, _) = cylinder();
    let whole = Extent2d::from_bounds(0.0, -2.0, TAU, 2.0).unwrap();
    let n = c
        .to_nurbs(&whole)
        .unwrap()
        .with_period(scx_nurbs_surface::ParamAxis::U)
        .unwrap();
    let (a, b) = (
        Surface::Nurbs(Arc::new(n.clone())),
        Surface::Nurbs(Arc::new(n)),
    );
    let ae = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
    let be = Extent2d::from_bounds(5.0, -1.0, 6.0, 1.0).unwrap();
    let Closed::Solved(Intersection::Coincident(pieces)) =
        intersect(&a, &ae, &b, &be, acc(), res())
    else {
        panic!("not coincident");
    };
    assert_eq!(pieces.len(), 1);
    let near = |got: &[Point2], want: [(f64, f64); 4]| {
        assert_eq!(got.len(), 4);
        for (g, (x, y)) in got.iter().zip(want) {
            assert!(
                (g.x - x).abs() < 1e-12 && (g.y - y).abs() < 1e-12,
                "{got:?}"
            );
        }
    };
    let e = 6.0 - TAU;
    near(
        &pieces[0].on_a,
        [(-1.0, -1.0), (e, -1.0), (e, 1.0), (-1.0, 1.0)],
    );
    near(
        &pieces[0].on_b,
        [(5.0 - e, -1.0), (6.0, -1.0), (6.0, 1.0), (5.0 - e, 1.0)],
    );
}

/// Row `PF5973`: a face that runs round past its net's seam has a box wider than a turn, and two
/// such patches of one net are still one surface: each turn they share is a piece, the same point
/// on both at every corner, and together the pieces cover both boxes.
#[test]
fn patches_of_one_net_wider_than_its_turn_share_every_turn() {
    let (c, _) = cylinder();
    let whole = Extent2d::from_bounds(0.0, -2.0, TAU, 2.0).unwrap();
    let net = c.to_nurbs(&whole).unwrap();
    let net = net.with_period(scx_nurbs_surface::ParamAxis::U).unwrap();
    let s = Surface::Nurbs(Arc::new(net));
    let ae = Extent2d::from_bounds(-0.5, -1.0, TAU + 0.5, 1.0).unwrap();
    // as wide, alike and a turn over, and a patch of a part of the turn
    for (b0, b1) in [
        (-0.5, TAU + 0.5),
        (TAU - 0.5, 2.0 * TAU + 0.5),
        (-0.25, 0.25),
    ] {
        let be = Extent2d::from_bounds(b0, -1.0, b1, 1.0).unwrap();
        for (x, y) in [(&ae, &be), (&be, &ae)] {
            let found = intersect(&s, x, &s, y, acc(), res());
            let Closed::Solved(Intersection::Coincident(pieces)) = found else {
                panic!("not coincident over {x:?} and {y:?}");
            };
            let mut reached = [f64::INFINITY, f64::NEG_INFINITY];
            for p in &pieces {
                assert!(p.on_a.iter().all(|&q| x.contains_point(q, 1e-12)));
                assert!(p.on_b.iter().all(|&q| y.contains_point(q, 1e-12)));
                for (&q, &r) in p.on_a.iter().zip(&p.on_b) {
                    assert!((s.point(q) - s.point(r)).length() < 1e-12, "{q:?} {r:?}");
                    reached = [reached[0].min(q.x), reached[1].max(q.x)];
                }
            }
            // `x` is covered but for what lies on no turn of `y`
            let part = y.size().x < TAU && x.size().x > TAU;
            let want = if part {
                [-0.25, TAU + 0.25]
            } else {
                [x.min().x, x.max().x]
            };
            assert!((reached[0] - want[0]).abs() < 1e-12, "{reached:?} {want:?}");
            assert!((reached[1] - want[1]).abs() < 1e-12, "{reached:?} {want:?}");
        }
    }
}

/// Two patches of one net too many turns apart or too many wide to tell their shifts apart are not
/// asked, in either order: at 2^53 turns one more turn is the same number. A shift that is told is
/// the exact one.
#[test]
fn patches_of_one_net_past_the_turns_that_are_told_are_declined() {
    use super::overlap::one_net;
    let bx = |lo: f64, hi: f64| Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap();
    let far = 9_007_199_254_740_992.0;
    let near = bx(0.0, 0.25);
    for off in [
        bx(far, far + 2.0),
        bx(-far - 2.0, -far),
        bx(2000.0, 2000.25),
        bx(0.0, 64.0),
    ] {
        for period in [[Some(1.0), None], [Some(1.0), Some(1.0)]] {
            assert!(one_net(&off, &near, period).is_none(), "{off:?}");
            assert!(one_net(&near, &off, period).is_none(), "{off:?}");
        }
    }
    for turns in [-1000.0, -3.0, 0.0, 1.0, 1000.0] {
        let off = bx(turns + 0.125, turns + 0.5);
        for (x, y) in [(&off, &near), (&near, &off)] {
            let met = one_net(x, y, [Some(1.0), None]).unwrap();
            assert_eq!(met.len(), 1, "{turns}");
            for (p, q) in met[0].on_a.iter().zip(&met[0].on_b) {
                assert_eq!((p.x - q.x).abs(), f64::abs(turns), "{p:?} {q:?}");
                assert_eq!(p.y, q.y);
            }
        }
    }
}

/// A shared piece has width only where its centroid stands off every side's chord by more
/// than half the reach (PF1516): a point, and a sliver within the reach of a line, are
/// touches; a square much wider than the reach is a region.
#[test]
fn an_overlap_has_width_only_past_the_reach() {
    let s = Surface::Plane(Plane::new(frame(
        [0.0; 3],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
    )));
    let piece = |pts: &[[f64; 2]]| super::Overlap {
        on_a: pts.iter().map(|p| Point2::new(p[0], p[1])).collect(),
        on_b: pts.iter().map(|p| Point2::new(p[0], p[1])).collect(),
    };
    let reach = 1e-4;
    assert!(!piece(&[]).has_width(&s, reach));
    assert!(!piece(&[[5.0, 0.8]]).has_width(&s, reach));
    assert!(!piece(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1e-5], [0.0, 1e-5]]).has_width(&s, reach));
    assert!(piece(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]).has_width(&s, reach));
    // PF3368: a clip of no width whose third side is a rounding long stands off every side's
    // middle, not off its chords.
    assert!(!piece(&[[0.0, 0.0], [5.0, 0.0], [5.0, -2e-300]]).has_width(&s, reach));
    assert!(!piece(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1e-5]]).has_width(&s, reach));
    assert!(piece(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]]).has_width(&s, reach));
    assert_eq!(
        super::centroid(&[Point2::new(0.0, 0.0), Point2::new(2.0, 4.0)]),
        Some(Point2::new(1.0, 2.0))
    );
}

/// The apple and the lemon of one spindle torus (each the procedural revolution of its arc)
/// meet at the two apexes only: a `Tangent` point at each apex both extents reach, from any
/// wedge of either; an apple cut short of an apex meets the lemon at the other only. The
/// same part twice, or a torus so near a horn one that the parts' generators meet at a fine
/// angle, is not read so (rig 23057 op #4, the profile's two revolves about the bend's axis).
#[test]
fn a_spindle_toruss_apple_and_lemon_touch_at_its_apexes() {
    use scx_surface::{SpindlePart, TorusPart};
    let part = |f: &Frame, major: f64, p: TorusPart| {
        let s = SpindlePart::new(f, Length::from_mm(major), Length::from_mm(1.0), p).unwrap();
        (Surface::Procedural(Arc::new(s.surface().clone())), s.over())
    };
    let tilted = Frame::new(
        Point3::new(2.0, 0.6, -0.1),
        Vec3::new(0.1, 0.2, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let world = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    for f in [world, tilted] {
        let o = f.origin();
        let z = f.z().as_vec();
        let (apple, ao) = part(&f, 0.6, TorusPart::Apple);
        let (lemon, lo) = part(&f, 0.6, TorusPart::Lemon);
        let wedge = |e: Extent2d, u0: f64, u1: f64| {
            Extent2d::from_bounds(u0, e.y_min(), u1, e.y_max()).unwrap()
        };
        let apexes = |got: Closed<Intersection>| -> Vec<Point3> {
            let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
                panic!("{got:?}");
            };
            assert!(curves.is_empty());
            points
                .iter()
                .map(|p| {
                    assert_eq!(p.contact, super::Contact::Tangent);
                    p.point
                })
                .collect()
        };
        for (ae, be) in [(ao, lo), (wedge(ao, 0.0, 0.22), wedge(lo, 0.5, 0.6))] {
            let got = apexes(intersect(&apple, &ae, &lemon, &be, acc(), res()));
            assert_eq!(got.len(), 2, "{got:?}");
            for (p, s) in got.iter().zip([1.0, -1.0]) {
                assert!((*p - (o + z * (0.8 * s))).length() < 1e-12, "{p:?}");
            }
        }
        // the apple short of one apex
        let short = Extent2d::from_bounds(
            ao.x_min(),
            ao.y_min(),
            ao.x_max(),
            0.5 * (ao.y_min() + ao.y_max()),
        )
        .unwrap();
        let got = apexes(intersect(&apple, &short, &lemon, &lo, acc(), res()));
        assert_eq!(got.len(), 1, "{got:?}");
        assert!(
            (apple.point(Point2::new(0.3, short.y_min())) - got[0]).length() < 1e-9,
            "{got:?}"
        );
        // the same part twice, and a near-horn torus's parts: not this answer
        assert!(!matches!(
            intersect(&apple, &ao, &apple, &ao, acc(), res()),
            Closed::Solved(Intersection::Pieces { .. })
        ));
        let (a2, a2o) = part(&f, 0.99, TorusPart::Apple);
        let (l2, l2o) = part(&f, 0.99, TorusPart::Lemon);
        assert!(!matches!(
            intersect(&a2, &a2o, &l2, &l2o, acc(), res()),
            Closed::Solved(Intersection::Pieces { .. })
        ));
    }
}

/// A plane through a spindle torus's axis cuts each part (the procedural revolution of its
/// arc) along the torus's meridians (PF1529, rig 23057 tilted: b10's end cap against the
/// lemon): the whole apple in two arcs from apex to apex, one on each side of the axis; a
/// lemon wedge at its end meridian in that meridian only; a wedge the plane misses in
/// nothing. Each piece lies on both surfaces and runs along `n_s x n_plane`. A plane off the
/// axis by a share of the tolerance is still read so; one off it by far more is not.
#[test]
fn a_plane_through_a_spindle_toruss_axis_cuts_its_parts_along_meridians() {
    use scx_surface::{SpindlePart, TorusPart};
    let tilted = frame([2.0, 0.6, -0.1], [0.1, 0.2, 1.0], [1.0, 0.0, 0.0]);
    let world = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    for f in [world, tilted] {
        let (o, z) = (f.origin(), f.z().as_vec());
        let part = |p: TorusPart| {
            let s = SpindlePart::new(&f, Length::from_mm(0.6), Length::from_mm(1.0), p).unwrap();
            (Surface::Procedural(Arc::new(s.surface().clone())), s.over())
        };
        let on_torus = |q: Point3| {
            let w = q - o;
            let h = w.dot(z);
            let rho = (w - z * h).length();
            let apple = (fmath::hypot(rho - 0.6, h) - 1.0).abs();
            let lemon = (fmath::hypot(rho + 0.6, h) - 1.0).abs();
            apple.min(lemon)
        };
        // The plane holding the axis and the surface's point at (u, its middle v), moved
        // `off` along its normal.
        let through = |s: &Surface, e: &Extent2d, u: f64, off: f64| {
            let q = s.point(Point2::new(u, 0.5 * (e.y_min() + e.y_max())));
            let w = q - o;
            let radial = (w - z * w.dot(z)).normalized().unwrap();
            let n = radial.cross(z);
            let fr = Frame::new(o + n * off, n, radial.as_vec()).unwrap();
            Plane::new(fr)
        };
        let big = square(3.0);
        let pieces = |s: &Surface, e: &Extent2d, p: &Plane, lemon: bool| {
            let got = intersect(s, e, &Surface::Plane(*p), &big, acc(), res());
            let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
                panic!("{got:?}");
            };
            assert!(points.is_empty(), "{points:?} {curves:?}");
            for c in &curves {
                assert_eq!(c.contact, super::Contact::Transversal);
                for k in 0..=8 {
                    let t = c.span.min() + (c.span.max() - c.span.min()) * f64::from(k) / 8.0;
                    let q = c.curve.point(t);
                    assert!(on_torus(q) < 1e-12, "{q:?}");
                    let d = (q - p.frame().origin()).dot(p.frame().z().as_vec()).abs();
                    assert!(d < 1e-9, "{d}");
                }
                // along n_s x n_plane at the middle
                let t = 0.5 * (c.span.min() + c.span.max());
                let (q, h) = (c.curve.point(t), 1e-6);
                let tangent = c.curve.point(t + h) - c.curve.point(t - h);
                // the torus formula's normal, the parts' own (scx_surface::spindle)
                let w = q - o;
                let d = (w - z * w.dot(z)).normalized().unwrap().as_vec();
                let ns = if lemon {
                    (o - d * 0.6) - q
                } else {
                    q - (o + d * 0.6)
                };
                assert!(tangent.dot(ns.cross(p.frame().z().as_vec())) > 0.0);
            }
            curves
        };
        let ends = |c: &super::IntersectionCurve| {
            let mut e = [c.span.min(), c.span.max()].map(|t| (c.curve.point(t) - o).dot(z));
            e.sort_by(f64::total_cmp);
            e
        };
        let (apple, ao) = part(TorusPart::Apple);
        let got = pieces(&apple, &ao, &through(&apple, &ao, 0.3, 0.0), false);
        assert_eq!(got.len(), 2, "{got:?}");
        for c in &got {
            let [lo, hi] = ends(c);
            assert!(
                (lo + 0.8).abs() < 1e-9 && (hi - 0.8).abs() < 1e-9,
                "{lo} {hi}"
            );
        }
        let (lemon, lo) = part(TorusPart::Lemon);
        let wedge = Extent2d::from_bounds(0.1, lo.y_min(), 0.32, lo.y_max()).unwrap();
        for off in [0.0, 3e-10, -3e-10] {
            let got = pieces(&lemon, &wedge, &through(&lemon, &wedge, 0.1, off), true);
            assert_eq!(got.len(), 1, "{got:?}");
            let [a, b] = ends(&got[0]);
            assert!((a + 0.8).abs() < 1e-9 && (b - 0.8).abs() < 1e-9, "{a} {b}");
        }
        // a wedge the plane misses but at the apexes: a touch at each
        let miss = intersect(
            &lemon,
            &wedge,
            &Surface::Plane(through(&lemon, &wedge, 0.5, 0.0)),
            &big,
            acc(),
            res(),
        );
        let Closed::Solved(Intersection::Pieces { curves, points }) = miss else {
            panic!("{miss:?}");
        };
        assert!(curves.is_empty(), "{curves:?}");
        assert_eq!(points.len(), 2, "{points:?}");
        for (p, s) in points.iter().zip([1.0, -1.0]) {
            assert_eq!(p.contact, super::Contact::Tangent);
            assert!((p.point - (o + z * (0.8 * s))).length() < 1e-12, "{p:?}");
        }
        // far off the axis: not the meridians (the section leaves the closed forms)
        let off = intersect(
            &lemon,
            &wedge,
            &Surface::Plane(through(&lemon, &wedge, 0.1, 1e-3)),
            &big,
            acc(),
            res(),
        );
        assert!(
            !matches!(&off, Closed::Solved(Intersection::Pieces { curves, .. }) if curves.len() == 1),
            "{off:?}"
        );
    }
}

/// A cylinder carrying an end meridian of a spindle torus part straight on, as a leg on a
/// bend (PF1551, brep-bench's elbow tighter than its tube), meets the part along that
/// meridian alone, tangent: from apex to apex on an apple or lemon wedge, at either end of
/// the wedge, in either order. A leg reaching back across the meridian's plane, standing off
/// it, or of another radius is not read so.
#[test]
fn a_leg_on_a_spindle_toruss_end_meridian_touches_it_along_the_meridian() {
    use scx_surface::{SpindlePart, TorusPart};
    let tilted = frame([2.0, 0.6, -0.1], [0.1, 0.2, 1.0], [1.0, 0.0, 0.0]);
    let world = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    for f in [world, tilted] {
        let (o, z) = (f.origin(), f.z().as_vec());
        for (p, lemon) in [(TorusPart::Apple, false), (TorusPart::Lemon, true)] {
            let s = SpindlePart::new(&f, Length::from_mm(0.6), Length::from_mm(1.0), p).unwrap();
            let part = Surface::Procedural(Arc::new(s.surface().clone()));
            let over = s.over();
            let wedge = Extent2d::from_bounds(0.1, over.y_min(), 0.32, over.y_max()).unwrap();
            for (u, away) in [(0.1, -1.0), (0.32, 1.0)] {
                // The meridian's half-plane, the way the part turns there, and its circle.
                let q = part.point(Point2::new(u, 0.5 * (over.y_min() + over.y_max())));
                let w = q - o;
                let radial = (w - z * w.dot(z)).normalized().unwrap().as_vec();
                let along = z.cross(radial) * away;
                let m = if lemon {
                    o - radial * 0.6
                } else {
                    o + radial * 0.6
                };
                let leg = |from: f64, to: f64, r: f64, gap: f64| {
                    let fr = Frame::new(m + along * gap, along, radial).unwrap();
                    let c = Cylinder::new(fr, Length::from_mm(r), Sense::Forward).unwrap();
                    let e = Extent2d::from_bounds(0.0, from, TAU * r, to).unwrap();
                    (Surface::Cylinder(c), e)
                };
                let (cyl, ce) = leg(0.0, 2.0, 1.0, 0.0);
                for first in [true, false] {
                    let got = if first {
                        intersect(&part, &wedge, &cyl, &ce, acc(), res())
                    } else {
                        intersect(&cyl, &ce, &part, &wedge, acc(), res())
                    };
                    let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
                        panic!("{got:?}");
                    };
                    assert!(points.is_empty(), "{points:?}");
                    assert_eq!(curves.len(), 1, "{curves:?}");
                    let c = &curves[0];
                    assert_eq!(c.contact, super::Contact::Tangent);
                    let mut hs = [c.span.min(), c.span.max()].map(|t| {
                        let p = c.curve.point(t);
                        assert!((p - (o + z * (p - o).dot(z))).length() < 1e-9, "{p:?}");
                        (p - o).dot(z)
                    });
                    hs.sort_by(f64::total_cmp);
                    assert!(
                        (hs[0] + 0.8).abs() < 1e-9 && (hs[1] - 0.8).abs() < 1e-9,
                        "{hs:?}"
                    );
                    for k in 0..=8 {
                        let t = c.span.min() + (c.span.max() - c.span.min()) * f64::from(k) / 8.0;
                        let p = c.curve.point(t);
                        // on the meridian circle, and on the part's side of the axis
                        assert!(((p - m).length() - 1.0).abs() < 1e-12, "{p:?}");
                        assert!((p - o).dot(along).abs() < 1e-12, "{p:?}");
                        assert!((p - o).dot(radial) > -1e-12, "{p:?}");
                    }
                }
                // across the plane, short of it, another radius: not this route
                for (from, to, r, gap) in [
                    (-0.5, 2.0, 1.0, 0.0),
                    (0.0, 2.0, 1.0, 0.1),
                    (0.0, 2.0, 1.1, 0.0),
                ] {
                    let (cyl, ce) = leg(from, to, r, gap);
                    assert!(super::spindle::end_cylinder(&part, &wedge, &cyl, &ce, 1e-6).is_none());
                }
            }
        }
    }
}

/// A ring torus carrying an end meridian of a spindle torus part on round a parallel axis in
/// that meridian's plane, as the next arc of a path after a bend tighter than its section
/// (PF3147), meets the part along that meridian alone, tangent: an apple's with the torus
/// turning away from it, a lemon's with the torus turning onto its side far enough to hold it
/// (the module docs' containment), the torus's axis either side of the meridian, at either
/// end of the wedge, in either order. A torus reaching back across the plane, of another
/// radius, off the meridian, on an apple's side, or round a lemon too short to hold it is not
/// read so.
#[test]
fn a_ring_torus_on_a_spindle_toruss_end_meridian_touches_it_along_the_meridian() {
    use scx_surface::{SpindlePart, Torus, TorusPart};
    let tilted = frame([2.0, 0.6, -0.1], [0.1, 0.2, 1.0], [1.0, 0.0, 0.0]);
    let world = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    for f in [world, tilted] {
        let (o, z) = (f.origin(), f.z().as_vec());
        for (p, lemon) in [(TorusPart::Apple, false), (TorusPart::Lemon, true)] {
            let s = SpindlePart::new(&f, Length::from_mm(0.6), Length::from_mm(1.0), p).unwrap();
            let part = Surface::Procedural(Arc::new(s.surface().clone()));
            let over = s.over();
            let wedge = Extent2d::from_bounds(0.1, over.y_min(), 0.32, over.y_max()).unwrap();
            for (u, away) in [(0.1, -1.0), (0.32, 1.0)] {
                // The meridian's half-plane, the way away from the part there, and its circle.
                let q = part.point(Point2::new(u, 0.5 * (over.y_min() + over.y_max())));
                let w = q - o;
                let radial = (w - z * w.dot(z)).normalized().unwrap().as_vec();
                let along = z.cross(radial) * away;
                let m = if lemon {
                    o - radial * 0.6
                } else {
                    o + radial * 0.6
                };
                // A torus of tube radius `small` about an axis parallel to the part's, `big`
                // from `m` along `across` times the plane's radial direction and `gap` off the
                // plane, turning `from..to` radians from the plane towards `side` times `along`.
                let ring =
                    |big: f64, small: f64, across: f64, gap: f64, side: f64, turn: [f64; 2]| {
                        let c = m + radial * (across * big) + along * gap;
                        let x = (m + along * gap - c).normalized().unwrap().as_vec();
                        let zt = if z.cross(x).dot(along * side) > 0.0 {
                            z
                        } else {
                            -z
                        };
                        let fr = Frame::new(c, zt, x).unwrap();
                        let t = Torus::new(
                            fr,
                            Length::from_mm(big),
                            Length::from_mm(small),
                            Sense::Forward,
                        )
                        .unwrap();
                        let lo = t.from_step(Point2::new(turn[0], 0.0));
                        let hi = t.from_step(Point2::new(turn[1], TAU));
                        let e = Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y).unwrap();
                        (Surface::Torus(t), e)
                    };
                // The way the torus turns: away from an apple, onto a lemon.
                let on = if lemon { -1.0 } else { 1.0 };
                for across in [1.0, -1.0] {
                    let (tor, te) = ring(3.0, 1.0, across, 0.0, on, [0.0, 0.5]);
                    for first in [true, false] {
                        let got = if first {
                            intersect(&part, &wedge, &tor, &te, acc(), res())
                        } else {
                            intersect(&tor, &te, &part, &wedge, acc(), res())
                        };
                        let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
                            panic!("{got:?}");
                        };
                        assert!(points.is_empty(), "{points:?}");
                        assert_eq!(curves.len(), 1, "{curves:?}");
                        let c = &curves[0];
                        assert_eq!(c.contact, super::Contact::Tangent);
                        let mut hs = [c.span.min(), c.span.max()].map(|t| {
                            let p = c.curve.point(t);
                            assert!((p - (o + z * (p - o).dot(z))).length() < 1e-9, "{p:?}");
                            (p - o).dot(z)
                        });
                        hs.sort_by(f64::total_cmp);
                        assert!(
                            (hs[0] + 0.8).abs() < 1e-9 && (hs[1] - 0.8).abs() < 1e-9,
                            "{hs:?}"
                        );
                        for k in 0..=8 {
                            let t =
                                c.span.min() + (c.span.max() - c.span.min()) * f64::from(k) / 8.0;
                            let p = c.curve.point(t);
                            // on the meridian circle, and on the part's side of the axis
                            assert!(((p - m).length() - 1.0).abs() < 1e-12, "{p:?}");
                            assert!((p - o).dot(along).abs() < 1e-12, "{p:?}");
                            assert!((p - o).dot(radial) > -1e-12, "{p:?}");
                        }
                    }
                    // across the plane, off the meridian, another radius, the other side, too
                    // short to hold a lemon: not this route
                    let mut not = vec![
                        (3.0, 1.0, 0.0, on, [-0.1, 0.5]),
                        (3.0, 1.0, 0.1, on, [0.0, 0.5]),
                        (3.0, 1.1, 0.0, on, [0.0, 0.5]),
                    ];
                    if lemon {
                        not.push((3.0, 1.0, 0.0, on, [0.0, 0.1]));
                    } else {
                        not.push((3.0, 1.0, 0.0, -on, [0.0, 0.5]));
                    }
                    for (big, small, gap, side, turn) in not {
                        let (tor, te) = ring(big, small, across, gap, side, turn);
                        let got = super::spindle::end_torus(&part, &wedge, &tor, &te, 1e-6);
                        assert!(
                            got.is_none(),
                            "{big} {small} {gap} {side} {turn:?}: {got:?}"
                        );
                    }
                }
            }
        }
    }
}

/// A cylinder on a spindle torus part's axis meets it in circles about the axis where their
/// meridians meet (row PF1647, the pin's #15049 cusp): the lemon's widest circle touches a
/// cylinder of radius `r - R`, tangent, also with the radius a tenth of the resolution either
/// way; a
/// narrower cylinder crosses the lemon, and any inside the apple's reach crosses the apple,
/// in two circles `+-sqrt(r^2 - d^2)` up the axis (`d` the cylinder's line's distance from
/// the meridian circle's centre); a wider one misses the lemon. In either order, on a
/// tilted torus too. A cylinder off the axis is not this route.
#[test]
fn a_cylinder_on_a_spindle_toruss_axis_meets_it_where_the_meridians_meet() {
    use super::Contact;
    use scx_surface::{SpindlePart, TorusPart};
    let tilted = frame([2.0, 0.6, -0.1], [0.1, 0.2, 1.0], [1.0, 0.0, 0.0]);
    let world = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let (big, small) = (0.6, 1.0);
    for f in [world, tilted] {
        let (o, z) = (f.origin(), f.z().as_vec());
        let cylinder = |r: f64, shift: f64| {
            let fr = Frame::new(o + f.x().as_vec() * shift, z, f.x().as_vec()).unwrap();
            let c = Cylinder::new(fr, Length::from_mm(r), Sense::Forward).unwrap();
            let e = Extent2d::from_bounds(0.0, -2.0, TAU * r, 2.0).unwrap();
            (Surface::Cylinder(c), e)
        };
        for (p, lemon) in [(TorusPart::Apple, false), (TorusPart::Lemon, true)] {
            let s = SpindlePart::new(&f, Length::from_mm(big), Length::from_mm(small), p).unwrap();
            let part = Surface::Procedural(Arc::new(s.surface().clone()));
            let over = s.over();
            let centre = if lemon { -big } else { big };
            // (cylinder radius, the circles' heights and contact; none: apart)
            let mut cases = vec![(0.3, Some(Contact::Transversal))];
            if lemon {
                for r in [small - big, small - big + 1e-10, small - big - 1e-10] {
                    cases.push((r, Some(Contact::Tangent)));
                }
                cases.push((0.5, None));
            } else {
                cases.push((1.2, Some(Contact::Transversal)));
            }
            for (r, contact) in cases {
                let (cyl, ce) = cylinder(r, 0.0);
                for first in [true, false] {
                    let got = if first {
                        intersect(&part, &over, &cyl, &ce, acc(), res())
                    } else {
                        intersect(&cyl, &ce, &part, &over, acc(), res())
                    };
                    let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
                        if contact.is_none() && matches!(got, Closed::Solved(Intersection::Empty)) {
                            continue;
                        }
                        panic!("{lemon} {r}: {got:?}");
                    };
                    assert!(points.is_empty(), "{lemon} {r}: {points:?}");
                    let Some(contact) = contact else {
                        assert!(curves.is_empty(), "{lemon} {r}: {curves:?}");
                        continue;
                    };
                    let d = (r - centre).abs();
                    let h = if contact == Contact::Tangent {
                        0.0
                    } else {
                        ((small - d) * (small + d)).sqrt()
                    };
                    let mut heights = Vec::new();
                    for c in &curves {
                        assert_eq!(c.contact, contact, "{lemon} {r}");
                        let mut at = None;
                        for k in 0..=8 {
                            let t =
                                c.span.min() + (c.span.max() - c.span.min()) * f64::from(k) / 8.0;
                            let q = c.curve.point(t) - o;
                            let hq = q.dot(z);
                            assert!(
                                ((q - z * hq).length() - r).abs() < 1e-9,
                                "{lemon} {r}: {q:?}"
                            );
                            assert!(at.is_none_or(|a: f64| (a - hq).abs() < 1e-9), "{lemon} {r}");
                            at = Some(hq);
                        }
                        heights.extend(at);
                    }
                    heights.sort_by(f64::total_cmp);
                    heights.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
                    let want: Vec<f64> = if h == 0.0 { vec![0.0] } else { vec![-h, h] };
                    assert_eq!(heights.len(), want.len(), "{lemon} {r}: {heights:?}");
                    for (got, want) in heights.iter().zip(&want) {
                        assert!((got - want).abs() < 1e-6, "{lemon} {r}: {heights:?}");
                    }
                }
            }
            // off the axis: not this route
            let (cyl, ce) = cylinder(small - big, 0.1);
            assert!(super::spindle::coaxial_cylinder(&part, &over, &cyl, &ce, 1e-6).is_none());
        }
    }
}

/// A ring torus and a cylinder of its tube's radius on a tangent of its centre circle (a
/// straight leg on a bend, PF1571, brep-bench's bull-nose run along a line and on round an
/// arc) meet along the meridian through the tangent point alone, tangent, where the extents
/// keep out the two crossing branches (`bend.rs`): the leg carrying the end meridian on
/// (any tube), the leg run back over the torus with the tube's inner half (the branches are on
/// the outer) or with the cylinder's outer quarter (the bull-nose's pair, the branches touching
/// the meridian at its lowest point), at either end, in either order, on a tilted torus too.
/// A leg standing off the tangent or of another radius, and extents that may hold a branch
/// (the cylinder's inner half over the tube's outer half), are not read so.
#[test]
fn a_leg_on_a_ring_torus_bend_touches_it_along_the_meridian() {
    use core::f64::consts::FRAC_PI_2;
    use scx_surface::Torus;
    // The cylinder's angles: whole, or the quarter from its lowest line out (away from the
    // torus's axis) or in.
    #[derive(Clone, Copy, PartialEq)]
    enum Around {
        Whole,
        OuterQuarter,
        InnerQuarter,
    }
    let tilted = frame([20.0, 10.0, -1.0], [0.1, 0.2, 1.0], [1.0, 0.0, 0.0]);
    let world = frame([20.0, 10.0, -1.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]);
    let (big, small) = (8.5, 0.5);
    for f in [world, tilted] {
        let (o, z) = (f.origin(), f.z().as_vec());
        let t = Torus::new(
            f,
            Length::from_mm(big),
            Length::from_mm(small),
            Sense::Forward,
        )
        .unwrap();
        let torus = Surface::Torus(t);
        // tube extents (v in turns from the outer equator): whole, inner lower quarter, outer
        // lower quarter
        for (v0, v1) in [(0.0, 1.0), (0.5, 0.75), (0.75, 1.0)] {
            let inner = v0 >= 0.5 && v1 <= 0.75;
            for (u, away) in [(0.0, -1.0), (0.25, 1.0)] {
                let te = Extent2d::from_bounds(0.0, v0, 0.25, v1).unwrap();
                let q = torus.point(Point2::new(u, 0.0));
                let w = q - o;
                let radial = (w - z * w.dot(z)).normalized().unwrap().as_vec();
                let along = z.cross(radial) * away;
                let m = o + radial * big;
                let leg = |from: f64, to: f64, r: f64, gap: f64, around: Around| {
                    // x down: the angle 0 on the lowest line, a quarter on to `radial` (the
                    // outer quarter, axis `radial x z`) or against it (inner, `z x radial`)
                    let k = z.cross(radial);
                    let axis = if around == Around::InnerQuarter {
                        k
                    } else {
                        -k
                    };
                    let fr = Frame::new(m + along * gap, axis, -z).unwrap();
                    let c = Cylinder::new(fr, Length::from_mm(r), Sense::Forward).unwrap();
                    let (lo, hi) = if axis.dot(along) > 0.0 {
                        (from, to)
                    } else {
                        (-to, -from)
                    };
                    let width = if around == Around::Whole {
                        TAU
                    } else {
                        FRAC_PI_2
                    };
                    let e = Extent2d::from_bounds(0.0, lo, width * r, hi).unwrap();
                    (Surface::Cylinder(c), e)
                };
                // (from, to, radius, gap, angles, the answer: the meridian's arc between
                // tube angles (in turns), no curve, or not read so)
                let lower = if inner { None } else { Some((0.75, 1.0)) };
                let cases = [
                    (0.0, 20.0, small, 0.0, Around::Whole, Some(Some((v0, v1)))),
                    (
                        -0.5,
                        20.0,
                        small,
                        0.0,
                        Around::Whole,
                        inner.then_some(Some((v0, v1))),
                    ),
                    (
                        -20.0,
                        0.0,
                        small,
                        0.0,
                        Around::Whole,
                        inner.then_some(Some((v0, v1))),
                    ),
                    (-20.0, 0.0, small, 0.0, Around::OuterQuarter, Some(lower)),
                    (
                        -20.0,
                        0.0,
                        small,
                        0.0,
                        Around::InnerQuarter,
                        inner.then_some(Some((v0, v1))),
                    ),
                    (0.0, 20.0, small, 0.1, Around::Whole, Some(None)),
                    (0.0, 20.0, 0.6, 0.0, Around::Whole, None),
                ];
                for (from, to, r, gap, around, want) in cases {
                    let (cyl, ce) = leg(from, to, r, gap, around);
                    for first in [true, false] {
                        let got = if first {
                            super::bend::meridian(&torus, &te, &cyl, &ce, 1e-9)
                        } else {
                            super::bend::meridian(&cyl, &ce, &torus, &te, 1e-9)
                        };
                        let what = format!("{v0} {v1} {u} {from} {to} {gap} {r}");
                        let (Some(got), Some(want)) = (got.clone(), want) else {
                            assert!(got.is_none() && want.is_none(), "{what} {got:?}");
                            continue;
                        };
                        if want.is_none() && matches!(got, Closed::Solved(Intersection::Empty)) {
                            continue;
                        }
                        let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
                            panic!("{what} {got:?}");
                        };
                        let at = |v: f64| {
                            let (sn, cs) = fmath::sin_cos(v * TAU);
                            m + (radial * cs + z * sn) * small
                        };
                        let Some((w0, w1)) = want else {
                            // the leg short of the meridian; the inner quarter against the
                            // outer quarter meets at the meridian's lowest point alone
                            assert!(curves.is_empty(), "{what} {curves:?}");
                            for p in &points {
                                assert!(p.point.distance(at(0.75)) < 1e-9, "{what} {p:?}");
                            }
                            continue;
                        };
                        assert!(points.is_empty(), "{what} {points:?}");
                        assert_eq!(curves.len(), 1, "{what} {curves:?}");
                        let c = &curves[0];
                        assert_eq!(c.contact, super::Contact::Tangent);
                        // the arc runs between the extents' tube angles
                        let (e0, e1) = (at(w0), at(w1));
                        let ends = [c.span.min(), c.span.max()].map(|s| c.curve.point(s));
                        let hit = |a: Point3, b: Point3| a.distance(b) < 1e-9;
                        assert!(
                            (hit(ends[0], e0) && hit(ends[1], e1))
                                || (hit(ends[0], e1) && hit(ends[1], e0)),
                            "{ends:?}"
                        );
                        for k in 0..=8 {
                            let s =
                                c.span.min() + (c.span.max() - c.span.min()) * f64::from(k) / 8.0;
                            let p = c.curve.point(s);
                            // on the meridian circle, in its plane
                            assert!(((p - m).length() - small).abs() < 1e-12, "{p:?}");
                            assert!((p - o).dot(along).abs() < 1e-12, "{p:?}");
                        }
                        // the full dispatch gives the same answer
                        let full = if first {
                            intersect(&torus, &te, &cyl, &ce, acc(), res())
                        } else {
                            intersect(&cyl, &ce, &torus, &te, acc(), res())
                        };
                        assert!(
                            matches!(&full, Closed::Solved(Intersection::Pieces { curves, .. }) if curves.len() == 1),
                            "{full:?}"
                        );
                    }
                }
            }
            // more than half a turn with the carrying leg: the tube's inner half only
            let wide = Extent2d::from_bounds(0.0, v0, 0.6, v1).unwrap();
            let q = torus.point(Point2::new(0.0, 0.0));
            let radial = ((q - o) - z * (q - o).dot(z))
                .normalized()
                .unwrap()
                .as_vec();
            let along = -z.cross(radial);
            let fr = Frame::new(o + radial * big, along, radial).unwrap();
            let c = Cylinder::new(fr, Length::from_mm(small), Sense::Forward).unwrap();
            let ce = Extent2d::from_bounds(0.0, 0.0, TAU * small, 20.0).unwrap();
            let got = super::bend::meridian(&torus, &wide, &Surface::Cylinder(c), &ce, 1e-9);
            assert_eq!(got.is_some(), inner);
        }
    }
}

/// Two ring tori of one tube radius on parallel axes whose level centre circles touch (two
/// bends in a row, PF1571: the bull-nose's corner at the join of the line and the arc
/// against the corner's sweep round the arc) meet along the meridian through the touch point
/// alone, tangent, where the extents keep out the crossing curve (`bend.rs`), outside and
/// inside, in either order; with the crossing curve's halves on the same side of the
/// meridian's plane they are not read so.
#[test]
fn two_ring_tori_bends_in_a_row_touch_along_the_meridian() {
    use scx_surface::Torus;
    let torus = |o: [f64; 3], x: [f64; 3], big: f64| {
        let f = frame(o, [0.0, 0.0, 1.0], x);
        Surface::Torus(
            Torus::new(
                f,
                Length::from_mm(big),
                Length::from_mm(0.5),
                Sense::Forward,
            )
            .unwrap(),
        )
    };
    let ext = |u: [f64; 2], v: [f64; 2]| Extent2d::from_bounds(u[0], v[0], u[1], v[1]).unwrap();
    // The corner: R 1.5 about (20, 0), u from +y over -x, its outer lower quarter.
    let a = torus([20.0, 0.0, -1.0], [0.0, 1.0, 0.0], 1.5);
    let ae = ext([0.0, 0.5], [0.75, 1.0]);
    let outer = torus([20.0, 10.0, -1.0], [0.0, -1.0, 0.0], 8.5);
    let inner = torus([20.0, -7.0, -1.0], [0.0, 1.0, 0.0], 8.5);
    let (bottom, out) = (Point3::new(20.0, 1.5, -1.5), Point3::new(20.0, 2.0, -1.0));
    // (the other torus, its extent, whether the meridian is the answer)
    let cases = [
        // outside, round the arc towards +x, its inner lower quarter: the sweep's wall
        (&outer, ext([0.0, 0.25], [0.5, 0.75]), true),
        // outside, its outer lower quarter, on the corner's side: the curve may be there
        (&outer, ext([-0.25, 0.0], [0.75, 1.0]), false),
        // inside, its outer lower quarter on the corner's side
        (&inner, ext([0.0, 0.25], [0.75, 1.0]), true),
        // inside, its inner lower quarter on the corner's side
        (&inner, ext([0.0, 0.25], [0.5, 0.75]), false),
    ];
    for (b, be, want) in cases {
        for first in [true, false] {
            let got = if first {
                super::bend::meridian(&a, &ae, b, &be, 1e-9)
            } else {
                super::bend::meridian(b, &be, &a, &ae, 1e-9)
            };
            let Some(got) = got else {
                assert!(!want, "{be:?}");
                continue;
            };
            assert!(want, "{be:?} {got:?}");
            let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
                panic!("{got:?}");
            };
            assert!(points.is_empty(), "{points:?}");
            assert_eq!(curves.len(), 1, "{curves:?}");
            let c = &curves[0];
            assert_eq!(c.contact, super::Contact::Tangent);
            let ends = [c.span.min(), c.span.max()].map(|s| c.curve.point(s));
            let hit = |p: Point3, q: Point3| p.distance(q) < 1e-9;
            assert!(
                (hit(ends[0], bottom) && hit(ends[1], out))
                    || (hit(ends[0], out) && hit(ends[1], bottom)),
                "{ends:?}"
            );
            for k in 0..=8 {
                let s = c.span.min() + (c.span.max() - c.span.min()) * f64::from(k) / 8.0;
                let p = c.curve.point(s);
                assert!((p.x - 20.0).abs() < 1e-12, "{p:?}");
                assert!(
                    (p.distance(Point3::new(20.0, 1.5, -1.0)) - 0.5).abs() < 1e-12,
                    "{p:?}"
                );
            }
        }
    }
}

/// PF1730: the helix a screw wall meets a coaxial cylinder along is the wall's row through
/// the profile's point at the radius, and the closed form gives that row with it as the
/// wall's pcurve: a line at the profile's parameter there (the flank from 4 by 0.4 reaches
/// 4.2 at `v = 0.5`), on the wall's side of the pair only, whose image on the wall's
/// definition stands within its stated gap of the curve all along. The Boolean proves a run
/// of it along a row of a wall of the same helix from that.
#[test]
fn a_screw_wall_and_coaxial_cylinder_give_the_helix_its_row_on_the_wall() {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let [(w, we), (c, ce)] = flank_and_rod(4.2, 0.0);
    let Surface::Procedural(wp) = &w else {
        panic!()
    };
    for (k, (a, ae, b, be)) in [(&w, &we, &c, &ce), (&c, &ce, &w, &we)]
        .into_iter()
        .enumerate()
    {
        let r = intersect(a, ae, b, be, coarse(), res);
        let x = curves(&r);
        assert_eq!(x.len(), 1, "{x:?}");
        assert!(x[0].pcurves[1 - k].is_none(), "the cylinder's side: {k}");
        let g = x[0].pcurves[k].as_ref().expect("the wall's row");
        assert_eq!((g.curve.degree(), g.curve.points().len()), (1, 2), "{k}");
        let gap = g.gap.mm();
        assert!(
            gap > 0.0 && gap < 1e-5,
            "{k}: gap {gap} past the resolution"
        );
        let span = x[0].span;
        for i in 0..=48 {
            let t = span.min() + span.length() * f64::from(i) / 48.0;
            let [u, v] = g.curve.point(t, scx_nurbs::Approach::Above).unwrap();
            assert!((v - 0.5).abs() < 1e-15, "{k}: v {v} at {t}");
            let on = wp.point(Point2::new(u, v));
            let d = on.distance(x[0].curve.point(t));
            assert!(d <= gap, "{k}: {d} past {gap} at {t}");
        }
    }
}

/// PF2853: `bend.rs` reads its pair within the tolerance, never as exactly touching, and
/// answers only the tangent meridian, so the rounded frames of a touching pair turned about
/// the cylinder's axis (PF2817's 28 turns, `scx-ssi` `cyl_torus.rs` `turned_frames`) cannot
/// make it certify a crossing. Over the test's whole extents it does not answer (the extents
/// may hold the crossing curve; the general method's `tube.rs` does). Over extents that keep
/// that curve out (the torus's inner half; the leg on one side of the meridian's plane and
/// the torus on the other) it answers a tangent meridian alone, every point of which lies on
/// both surfaces within a few roundings, far inside the tolerance.
#[test]
fn a_turned_leg_on_a_bend_reads_only_the_tangent_meridian() {
    use scx_surface::Torus;
    let turned = |th: f64| {
        let (s, c) = (fmath::sin(th), fmath::cos(th));
        let ft = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -s, c), Vec3::X).unwrap();
        let fk = Frame::new(
            Point3::new(-12.0, 10.0 * c, 10.0 * s),
            Vec3::X,
            Vec3::new(0.0, c, s),
        )
        .unwrap();
        (ft, fk)
    };
    let ext = |u: [f64; 2], v: [f64; 2]| Extent2d::from_bounds(u[0], v[0], u[1], v[1]).unwrap();
    let (cyl_whole, cyl_ahead) = (
        ext([0.0, TAU * 2.0], [0.0, 24.0]),
        ext([0.0, TAU * 2.0], [12.0, 24.0]),
    );
    let (tor_whole, tor_inner, tor_behind) = (
        ext([0.0, 1.0], [0.0, 1.0]),
        ext([0.0, 1.0], [0.25, 0.75]),
        ext([0.25, 0.75], [0.0, 1.0]),
    );
    let tol = 1e-9;
    let angles = (0..24)
        .map(|k| 0.001 + f64::from(k) * 0.000_731)
        .chain([0.123_456, 0.3, 0.7, 1.1, 0.0]);
    let mut worst: f64 = 0.0;
    for th in angles {
        let (ft, fk) = turned(th);
        let t = Torus::new(
            ft,
            Length::from_mm(10.0),
            Length::from_mm(2.0),
            Sense::Forward,
        )
        .unwrap();
        let c = Cylinder::new(fk, Length::from_mm(2.0), Sense::Forward).unwrap();
        let (a, b) = (Surface::Torus(t), Surface::Cylinder(c));
        // the distances of `p` from the torus and the cylinder, in their frames
        let off = |p: Point3| {
            let q = ft.to_local(p);
            let to_torus = (fmath::hypot(fmath::hypot(q.x, q.y) - 10.0, q.z) - 2.0).abs();
            let k = fk.to_local(p);
            let to_cyl = (fmath::hypot(k.x, k.y) - 2.0).abs();
            to_torus.max(to_cyl)
        };
        for first in [true, false] {
            let ask = |te: &Extent2d, ce: &Extent2d| {
                if first {
                    super::bend::meridian(&a, te, &b, ce, tol)
                } else {
                    super::bend::meridian(&b, ce, &a, te, tol)
                }
            };
            assert!(ask(&tor_whole, &cyl_whole).is_none(), "{th}: whole extents");
            for (te, ce) in [(&tor_inner, &cyl_whole), (&tor_behind, &cyl_ahead)] {
                let got = ask(te, ce).unwrap_or_else(|| panic!("{th} {te:?} {ce:?}"));
                let Closed::Solved(Intersection::Pieces { curves, points }) = got else {
                    panic!("{th}: {got:?}");
                };
                assert!(!curves.is_empty(), "{th}");
                for p in &points {
                    assert_eq!(p.contact, super::Contact::Tangent, "{th}");
                    worst = worst.max(off(p.point));
                }
                for cv in &curves {
                    assert_eq!(cv.contact, super::Contact::Tangent, "{th}");
                    for k in 0..=16 {
                        let s =
                            cv.span.min() + (cv.span.max() - cv.span.min()) * f64::from(k) / 16.0;
                        worst = worst.max(off(cv.curve.point(s)));
                    }
                }
            }
        }
    }
    assert!(worst <= 64.0 * f64::EPSILON * 12.0, "{worst}");
}

/// PF3553: a plane cutting a ring torus's tube on its outside by less than the resolution
/// (`3e-6` and `1e-7` of a `1e-5` resolution) is one touch at the torus's deepest point past
/// it, exactly, at the outer equator and at 60 degrees round the tube, in place and turned
/// and moved far off; a cut at the resolution is not a point (a spiric oval, `General` as
/// before). The general path read the shallow cut as a touch some `2e-4` off the deepest
/// point (at its loop's centroid).
#[test]
fn a_plane_cutting_a_torus_tube_under_the_resolution_touches_it_at_the_deepest_point() {
    use scx_surface::Torus;
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let (big, small) = (4.0, 1.5);
    let axis = Vec3::new(1.0, 2.0, 3.0).normalized().unwrap().as_vec();
    let turn = |q: Vec3, angle: f64| -> Vec3 {
        let (s, c) = fmath::sin_cos(angle);
        q * c + axis.cross(q) * s + axis * (axis.dot(q) * (1.0 - c))
    };
    for (o, angle) in [
        (Point3::new(0.0, 0.0, 0.0), 0.0),
        (Point3::new(0.0, 0.0, 0.0), 0.7),
        (Point3::new(1234.5, -876.25, 432.125), 0.7),
    ] {
        let put = |q: Point3| o + turn(q - Point3::new(0.0, 0.0, 0.0), angle);
        let z = turn(Vec3::new(0.0, 0.0, 1.0), angle);
        let x = turn(Vec3::new(1.0, 0.0, 0.0), angle);
        let torus = Torus::new(
            Frame::new(o, z, x).unwrap(),
            Length::from_mm(big),
            Length::from_mm(small),
            Sense::Forward,
        )
        .unwrap();
        let te = Extent2d::from_bounds(0.0, 0.0, TAU, TAU).unwrap();
        for phi in [0.0, PI / 3.0] {
            let (ps, pc) = fmath::sin_cos(phi);
            let n0 = Vec3::new(pc, 0.0, ps);
            let deepest = put(Point3::new(big, 0.0, 0.0) + n0 * small);
            let n = turn(n0, angle);
            let side = turn(Vec3::new(0.0, 1.0, 0.0), angle);
            for (depth, touch) in [(3e-6, true), (1e-7, true), (1.2e-5, false)] {
                let plane = Plane::new(Frame::new(deepest - n * depth, n, side).unwrap());
                let got = intersect(
                    &Surface::Torus(torus),
                    &te,
                    &Surface::Plane(plane),
                    &square(1.0),
                    acc(),
                    res,
                );
                let one = match &got {
                    Closed::Solved(Intersection::Pieces { curves, points })
                        if curves.is_empty() && points.len() == 1 =>
                    {
                        points.first().map(|p| p.point)
                    }
                    _ => None,
                };
                let name = format!("o {o:?} turn {angle} phi {phi} depth {depth}");
                if touch {
                    let p = one.unwrap_or_else(|| panic!("{name}: {got:?}"));
                    assert!(
                        p.distance(deepest) <= 1e-12 * (1.0 + o.x.abs()),
                        "{name}: {p:?}"
                    );
                } else {
                    assert!(one.is_none(), "{name}: {got:?}");
                }
            }
        }
    }
}

/// Two ring tori linked, each centre on the other's centre circle, the axes square to each
/// other and to the line of centres, the tube radii adding up to the major radius `R`
/// (`linked.rs`, row PF5216, SolidCraft #32155): they touch along `C_1`, the circle of radius
/// `r_A` about `o_B` square to `z_B`, and `C_2`, the circle of radius `r_B` about `o_A` square
/// to `z_A`, both tangent and both starting and ending where they cross, `o_A + r_B x`. Each
/// point of each circle is on both tori (the tori's equations, to rounding). A tube a
/// thousandth thicker is no such pair.
#[test]
fn linked_tori_touching_along_two_circles_are_read_in_closed_form() {
    use scx_surface::Torus;
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    // A torus's equation at `p`: zero on it.
    let on = |o: Point3, z: Vec3, big: f64, small: f64, p: Point3| {
        let w = p - o;
        let h = w.dot(z);
        let rho = (w - z * h).length();
        ((rho - big) * (rho - big) + h * h).sqrt() - small
    };
    let turned = Vec3::new(1.0, 2.0, 2.0) * (1.0 / 3.0);
    let turn = |v: Vec3| {
        // About (1, 2, 2) / 3 by 0.7 (the pin's turned pose).
        let (s, c) = fmath::sin_cos(0.7);
        v * c + turned.cross(v) * s + turned * (turned.dot(v) * (1.0 - c))
    };
    for (big, ra, rb) in [(30.0, 15.0, 15.0), (30.0, 10.0, 20.0), (0.3, 0.05, 0.25)] {
        for (pose, far) in [(false, [0.0; 3]), (true, [100.0, -200.0, 50.0])] {
            let place = |v: [f64; 3]| {
                let v = Vec3::new(v[0], v[1], v[2]);
                if pose { turn(v) } else { v }
            };
            let o = Point3::new(far[0], far[1], far[2]);
            let (x, y, z) = (
                place([1.0, 0.0, 0.0]),
                place([0.0, 1.0, 0.0]),
                place([0.0, 0.0, 1.0]),
            );
            let oa = o;
            let ob = o + x * big;
            let ta = Torus::new(
                Frame::new(oa, z, y).unwrap(),
                Length::from_mm(big),
                Length::from_mm(ra),
                Sense::Forward,
            )
            .unwrap();
            let tb = Torus::new(
                Frame::new(ob, y, x).unwrap(),
                Length::from_mm(big),
                Length::from_mm(rb),
                Sense::Forward,
            )
            .unwrap();
            let (a, b) = (Surface::Torus(ta), Surface::Torus(tb));
            let node = oa + x * rb;
            let what = format!("R {big} r {ra} {rb} turned {pose}");
            for first in [true, false] {
                let got = if first {
                    super::linked::touching(&a, &whole, &b, &whole, 1e-9)
                } else {
                    super::linked::touching(&b, &whole, &a, &whole, 1e-9)
                };
                let Some(Closed::Solved(Intersection::Pieces { curves, points })) = got else {
                    panic!("{what} {got:?}");
                };
                assert_eq!(curves.len(), 2, "{what} {curves:?}");
                assert!(
                    points
                        .iter()
                        .all(|p| p.point.distance(node) < 1e-9 * big.max(1.0)),
                    "{what} {points:?}"
                );
                let mut radii = Vec::new();
                for c in &curves {
                    assert_eq!(c.contact, super::Contact::Tangent, "{what}");
                    for s in [c.span.min(), c.span.max()] {
                        assert!(
                            c.curve.point(s).distance(node) < 1e-9 * big.max(1.0),
                            "{what}"
                        );
                    }
                    for k in 0..16 {
                        let s = c.span.min() + c.span.length() * f64::from(k) / 16.0;
                        let p = c.curve.point(s);
                        let off = on(oa, z, big, ra, p).abs().max(on(ob, y, big, rb, p).abs());
                        assert!(off < 1e-12 * (big + far[1].abs()), "{what} {p:?} {off}");
                    }
                    let m = c.curve.point(c.span.mid());
                    radii.push(m.distance(oa).min(m.distance(ob)));
                }
                radii.sort_by(f64::total_cmp);
                let mut want = [ra, rb];
                want.sort_by(f64::total_cmp);
                // Each circle's middle is across it from the node, its radius from its centre.
                for (r, w) in radii.iter().zip(want) {
                    assert!((r - w).abs() < 1e-9 * big, "{what} {radii:?}");
                }
            }
            // A tube a thousandth of `R` thicker: the tori overlap, no such pair.
            let thick = Surface::Torus(
                Torus::new(
                    Frame::new(ob, y, x).unwrap(),
                    Length::from_mm(big),
                    Length::from_mm(rb + 1e-3 * big),
                    Sense::Forward,
                )
                .unwrap(),
            );
            assert!(
                super::linked::touching(&a, &whole, &thick, &whole, 1e-9).is_none(),
                "{what}"
            );
        }
    }
}

/// PF6263: two caps of one sphere either side of its pole (the ball less `|x| < d`, axis
/// `z`), as their faces' boxes chart them: their angles `2 asin(d / r)` apart, both reaching
/// `asin(d / r)` from the poles. Over all of `v` the angle cannot tell a gap from a touch
/// near the poles, where the boxes' corners close in (the pair went to the general method,
/// which cannot trace one sphere against itself: refused, or a hang at `d` 1e-4). Read piece
/// by piece of `v`, the boxes share no piece with width: only touches within the tolerance
/// about the poles, where their corners come within it. The same boxes nearer the equator are apart, as before.
#[test]
fn two_caps_of_one_sphere_across_its_pole_share_no_piece_with_width() {
    let r = 10.0;
    let k = Sphere::new(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    let s = Surface::Sphere(k);
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let step_box = |u: [f64; 2], v: [f64; 2]| {
        let [p, q] = [
            k.from_step(Point2::new(u[0], v[0])),
            k.from_step(Point2::new(u[1], v[1])),
        ];
        Extent2d::from_bounds(p.x.min(q.x), p.y.min(q.y), p.x.max(q.x), p.y.max(q.y)).unwrap()
    };
    for d in [1e-3, 1e-4, 2e-5] {
        let e = fmath::asin(d / r);
        let h = PI / 2.0;
        let v = [-h + e, h - e];
        let a = step_box([-h + e, h - e], v);
        let b = step_box([h + e, 3.0 * h - e], v);
        for (x, y) in [(&a, &b), (&b, &a)] {
            match intersect(&s, x, &s, y, acc(), res) {
                Closed::Solved(Intersection::Coincident(pieces)) => {
                    assert!(!pieces.is_empty(), "d {d}");
                    for o in &pieces {
                        assert!(!o.has_width(&s, res.zone().mm()), "d {d}: {o:?}");
                        // Each touch lies about a pole, where the boxes' corners, `2 rho sin e`
                        // apart at `rho` from the axis, are within the tolerance.
                        for q in &o.on_a {
                            let p = s.point(*q);
                            let rho = fmath::hypot(p.x, p.y);
                            let most = 1.1 * res.zone().mm() / (2.0 * fmath::sin(e));
                            assert!(rho <= most, "d {d}: {q:?} at {rho} from the axis");
                        }
                    }
                }
                other => panic!("d {d}: {other:?}"),
            }
        }
        // Nearer the equator the same angles are apart.
        let v = [-1.0, 1.0];
        let a = step_box([-h + e, h - e], v);
        let b = step_box([h + e, 3.0 * h - e], v);
        assert!(matches!(
            intersect(&s, &a, &s, &b, acc(), res),
            Closed::Solved(Intersection::Empty)
        ));
    }
}

/// PF6263 review zzPZ: two patches of one ring torus (major 10, minor 2) a millionth of a
/// radian apart about its axis, over the same quarter of the tube. Their nearest points are
/// at least `10 + 2 cos 1` from the axis, so even the closest chord across the gap,
/// `2 (10 + 2 cos 1) sin(5e-7)` about 1.1e-5, is past the 1e-5 zone: apart, never a touch.
/// The torus's distances from the axis are the same for every piece of the tube, so reading
/// the pair piece by piece gains nothing (it halved both halves to the depth): undecided over
/// the whole, as before PF6263, on bounded work.
#[test]
fn two_patches_of_one_torus_a_hair_apart_are_no_touch() {
    let k = Torus::new(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(10.0),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    let s = Surface::Torus(k);
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let step_box = |u: [f64; 2], v: [f64; 2]| {
        let [p, q] = [
            k.from_step(Point2::new(u[0], v[0])),
            k.from_step(Point2::new(u[1], v[1])),
        ];
        Extent2d::from_bounds(p.x.min(q.x), p.y.min(q.y), p.x.max(q.x), p.y.max(q.y)).unwrap()
    };
    let a = step_box([0.0, 1.0], [0.0, 1.0]);
    let b = step_box([1.000_001, 2.0], [0.0, 1.0]);
    for (x, y) in [(&a, &b), (&b, &a)] {
        match intersect(&s, x, &s, y, acc(), res) {
            Closed::Solved(Intersection::Coincident(pieces)) => panic!("a touch: {pieces:?}"),
            Closed::General | Closed::Solved(Intersection::Empty) => {}
            other => panic!("{other:?}"),
        }
    }
}

/// PF6263 review zzQN: two concentric spheres of radii 10 and 10.000009 on one axis, their
/// patches a millionth of a radian apart in longitude (STEP `u` [0, 1] and [1.0000012, 2],
/// `v` [0, 1], each through its own sphere's chart). Their nearest points, at latitude 1,
/// are `hypot(9e-6, 2 sqrt(10 * 10.000009) cos 1 sin 6e-7)`, about 1.109e-5 apart, past the
/// 1e-5 zone: no touch. The chords alone, read on one sphere, leave the radii's 9e-6 out, so
/// the piece-by-piece reading is for one geometric sphere only; this pair stays undecided
/// over the whole (the general method's), as before PF6263.
#[test]
fn two_spheres_a_radius_hair_apart_patches_beside_each_other_are_no_touch() {
    let sphere = |r: f64| {
        Sphere::new(
            frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap()
    };
    let (ka, kb) = (sphere(10.0), sphere(10.000_009));
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let step_box = |k: &Sphere, u: [f64; 2], v: [f64; 2]| {
        let [p, q] = [
            k.from_step(Point2::new(u[0], v[0])),
            k.from_step(Point2::new(u[1], v[1])),
        ];
        Extent2d::from_bounds(p.x.min(q.x), p.y.min(q.y), p.x.max(q.x), p.y.max(q.y)).unwrap()
    };
    let (a, b) = (Surface::Sphere(ka), Surface::Sphere(kb));
    let ea = step_box(&ka, [0.0, 1.0], [0.0, 1.0]);
    let eb = step_box(&kb, [1.000_001_2, 2.0], [0.0, 1.0]);
    for (x, xe, y, ye) in [(&a, &ea, &b, &eb), (&b, &eb, &a, &ea)] {
        match intersect(x, xe, y, ye, acc(), res) {
            Closed::Solved(Intersection::Coincident(pieces)) => panic!("a touch: {pieces:?}"),
            Closed::General | Closed::Solved(Intersection::Empty) => {}
            other => panic!("{other:?}"),
        }
    }
}

/// PF6263 review zzQY: one sphere of radius 10, patch A at latitudes [pi/2 - 2e-6, pi/2]
/// (STEP `u` [0, 1]) and B at [0, pi/2 - 2.9e-6] (`u` [1.504, 3]). B stays at least
/// `10 sin 2.9e-6` from the axis and the longitudes are at least 0.504 apart, so every pair
/// is at least `10 sin(2.9e-6) sin(0.504)`, about 1.4005e-5, apart, past the 1e-5 zone: no
/// touch. The two latitude ranges are 0.9e-6 apart, within the latitude `touch`, and pair
/// as one zero-width piece whose ends differ; the piece-by-piece chord reading, which
/// leaves that gap out, is not for it.
#[test]
fn two_patches_of_one_sphere_a_latitude_hair_apart_near_its_pole_are_no_touch() {
    let k = Sphere::new(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(10.0),
        Sense::Forward,
    )
    .unwrap();
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let step_box = |u: [f64; 2], v: [f64; 2]| {
        let [p, q] = [
            k.from_step(Point2::new(u[0], v[0])),
            k.from_step(Point2::new(u[1], v[1])),
        ];
        Extent2d::from_bounds(p.x.min(q.x), p.y.min(q.y), p.x.max(q.x), p.y.max(q.y)).unwrap()
    };
    let h = core::f64::consts::FRAC_PI_2;
    let s = Surface::Sphere(k);
    let ea = step_box([0.0, 1.0], [h - 2e-6, h]);
    let eb = step_box([1.504, 3.0], [0.0, h - 2.9e-6]);
    for (xe, ye) in [(&ea, &eb), (&eb, &ea)] {
        match intersect(&s, xe, &s, ye, acc(), res) {
            Closed::Solved(Intersection::Coincident(pieces)) => panic!("a touch: {pieces:?}"),
            Closed::General | Closed::Solved(Intersection::Empty) => {}
            other => panic!("{other:?}"),
        }
    }
}
