// Written for solidcorex. Apache-2.0.
//! An analytic curve against a NURBS surface through [`intersect_curve`] (research 77 §6.3,
//! RY2), judged against closed forms:
//! - a line through the exact rational sphere meets it twice, each at `|p - c| = r` and at
//!   the `t` the quadratic gives; one through the seam and the knot lines (the equator, the
//!   quarter meridians) gives no doubled or lost hit;
//! - a line tangent to the exact rational cylinder gives one tangent at the touching point,
//!   and so does a big circle grazing it on the edge of its extent (PT45c), and an arc
//!   tangent to it in the plane of its bottom edge, whichever way its feet round across
//!   that edge (PF2008);
//! - a line along a ruling of a bilinear patch gives one overlap over the ruling; one
//!   crossing it a rounding past a side of its extent crosses on the side (PF2414);
//! - a line along a straight span of a patch's boundary overlaps it with no search, rational
//!   or not; one off the boundary, or a boundary outside the face's extent, is no overlap;
//! - a line on a patch up to a crease overlaps it to the crease; one through the crease alone
//!   crosses there once (PF1075);
//! - a circle crossing the sphere gives its two crossings;
//! - a circle beside the sphere at one distance all round is clear of it within a budget that
//!   holds only if boxes are dropped along the surface's normal (N1a);
//! - a line along `-y` crossing a thread band, whose feet run past the band's end to the side
//!   of the box they were proved in, crosses where `C_x(u) = x0` (PF1936);
//! - a curve leaving a flat patch from its side close to its plane touches it at its end;
//!   from a few tolerances inside the side it overlaps it, its feet on the patch (PF2712);
//! - a line on a flat top leaving a round's contact line from its end touches the round there, at
//!   any angle; one that runs along that line overlaps it (PF8250);
//! - a line standing in a ball's cut rim is met at its end while that is within the tolerance
//!   of the rim, and nowhere past it; a ball's equator overlaps the half ball it is the side
//!   of all the way round, a bore's circle a ball's rim up to the tolerance (PF8360);
//! - a line ending a rounding short of a patch meets it at its end, the hit's `uv` the end's
//!   own foot, whichever end it is and however steeply it leaves (PF6533);
//! - a line leaving a loft's rounded wall at a corner, along the section, touches it there
//!   once, however far from square the wall's rulings are to the section;
//! - a second contact along a skew wall's side, the feet past it, is found or undecided;
//! - a tube's ring past the seam a face ends at meets it at the seam alone; a line through a
//!   round wall beside its rim meets it once, and one within the tolerance to its ends overlaps;
//! - the budget and the stop end the search with their errors; a search that finishes gives
//!   the same bits under any budget (a NURBS curve: `nurbs_curve_hits.rs`).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use core::f64::consts::TAU;

use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{
    Cone, Contact, CurveSurfaceHit, Cylinder, Sphere, Surface, SurfaceError, intersect_curve,
};

const TOL: f64 = 1e-6;

fn zone() -> Resolution {
    Resolution::new(Length::from_mm(TOL)).unwrap()
}

fn bounds(s: &Surface, v_far: f64) -> Extent2d {
    let side = |d: ParamDomain| match d {
        ParamDomain::Periodic { period, base, .. } => (base, base + period),
        ParamDomain::Bounded(e) => (e.min(), e.max()),
        _ => (-v_far, v_far),
    };
    let d = s.domain();
    let (u, v) = (side(d.u), side(d.v));
    Extent2d::from_bounds(u.0, v.0, u.1, v.1).unwrap()
}

/// The exact rational sphere of radius `r` about `c`, over its whole domain.
fn sphere(c: Point3, r: f64) -> (Surface, Extent2d) {
    let f = Frame::new(c, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let s: Surface = Sphere::new(f, Length::from_mm(r), Sense::Forward)
        .unwrap()
        .into();
    let se = bounds(&s, 0.0);
    (Surface::from(s.to_nurbs(&se).unwrap()), se)
}

fn line(o: [f64; 3], d: [f64; 3]) -> Curve {
    Line::new(Point3::new(o[0], o[1], o[2]), Vec3::new(d[0], d[1], d[2]))
        .unwrap()
        .into()
}

fn hits(
    c: &Curve,
    ce: &Extent1d,
    s: &Surface,
    se: &Extent2d,
) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
    intersect_curve(c, ce, s, se, zone(), &mut Budget::unlimited(), &Stop::new())
}

fn points(h: &[CurveSurfaceHit]) -> Vec<(f64, Point3, Contact)> {
    h.iter()
        .map(|h| match h {
            CurveSurfaceHit::Point {
                t, point, contact, ..
            } => (*t, *point, *contact),
            CurveSurfaceHit::Overlap { t } => panic!("an overlap {t:?} in {h:?}"),
        })
        .collect()
}

/// The two `t` at which `o + t d` meets the sphere, from the quadratic.
fn roots(o: [f64; 3], d: [f64; 3], c: Point3, r: f64) -> Option<[f64; 2]> {
    let q = [o[0] - c.x, o[1] - c.y, o[2] - c.z];
    let a = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
    let b = 2.0 * (q[0] * d[0] + q[1] * d[1] + q[2] * d[2]);
    let k = q[0] * q[0] + q[1] * q[1] + q[2] * q[2] - r * r;
    let disc = b * b - 4.0 * a * k;
    (disc > 0.0).then(|| {
        let s = disc.sqrt();
        [(-b - s) / (2.0 * a), (-b + s) / (2.0 * a)]
    })
}

#[test]
fn a_line_through_the_sphere_meets_it_at_the_radius() {
    let (c, r) = (Point3::new(0.3, -0.2, 0.1), 2.0);
    let (s, se) = sphere(c, r);
    let ce = Extent1d::new(-50.0, 50.0).unwrap();
    let mut n = 0;
    // Off-centre lines in many directions, none through a pole.
    for i in 0..24 {
        let a = 0.37 + i as f64 * 0.61;
        let b = 0.11 + i as f64 * 0.29;
        let d = [
            fmath::cos(a) * fmath::cos(b),
            fmath::sin(a) * fmath::cos(b),
            0.8 * fmath::sin(b),
        ];
        let off = (i % 5) as f64 * 0.35;
        let o = [
            c.x + off * fmath::sin(a),
            c.y - off * fmath::cos(a),
            c.z + 0.05 * i as f64 - 0.4,
        ];
        let want = roots(o, d, c, r).unwrap();
        let got = points(&hits(&line(o, d), &ce, &s, &se).unwrap());
        assert_eq!(got.len(), 2, "line {i}: {got:?}");
        for ((t, p, contact), w) in got.iter().zip(want) {
            assert_eq!(*contact, Contact::Crossing, "line {i}");
            let dist = (*p - c).length();
            assert!((dist - r).abs() <= 4.0 * TOL, "line {i}: |p| = {dist}");
            let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            assert!((t - w).abs() * len <= 4.0 * TOL, "line {i}: t {t} vs {w}");
            n += 1;
        }
    }
    assert_eq!(n, 48);
}

#[test]
fn a_line_through_the_seam_and_the_knot_lines_meets_each_place_once() {
    let (c, r) = (Point3::new(0.0, 0.0, 0.0), 1.5);
    let (s, se) = sphere(c, r);
    let ce = Extent1d::new(-10.0, 10.0).unwrap();
    // Along x and y through the centre on the equator: the seam (u = 0), the quarter
    // meridians and the equator are all knot lines of the exact rational image.
    for d in [
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [-1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
    ] {
        let got = points(&hits(&line([0.0; 3], d), &ce, &s, &se).unwrap());
        assert_eq!(got.len(), 2, "{d:?}: {got:?}");
        let len = (d[0] * d[0] + d[1] * d[1]).sqrt();
        for ((t, p, contact), w) in got.iter().zip([-r / len, r / len]) {
            assert_eq!(*contact, Contact::Crossing);
            assert!((t - w).abs() * len <= 4.0 * TOL, "{d:?}: {t} vs {w}");
            assert!(((*p - c).length() - r).abs() <= 4.0 * TOL);
        }
    }
    // Through a knot line off the equator, crossing the meridian u = a quarter.
    let got = points(&hits(&line([0.0, -5.0, 0.7], [0.0, 1.0, 0.0]), &ce, &s, &se).unwrap());
    assert_eq!(got.len(), 2, "{got:?}");
}

#[test]
fn a_line_tangent_to_the_cylinder_touches_it_once() {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cyl: Surface = Cylinder::new(f, Length::from_mm(1.0), Sense::Forward)
        .unwrap()
        .into();
    let se = bounds(&cyl, 5.0);
    let s = Surface::from(cyl.to_nurbs(&se).unwrap());
    let ce = Extent1d::new(-4.0, 4.0).unwrap();
    // x = 1 along y at height 0.3 (touching at u = 0, the seam), and x = -1 along y
    // (touching across a knot line), and a skew tangent at y = 1.
    for (o, d, at) in [
        ([1.0, -2.0, 0.3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.3]),
        ([-1.0, 0.5, -1.2], [0.0, -1.0, 0.0], [-1.0, 0.0, -1.2]),
        ([-0.7, 1.0, 0.2], [1.0, 0.0, 0.4], [0.0, 1.0, 0.48]),
    ] {
        let got = points(&hits(&line(o, d), &ce, &s, &se).unwrap());
        assert_eq!(got.len(), 1, "{o:?}: {got:?}");
        let (_, p, contact) = got[0];
        assert_eq!(contact, Contact::Tangent, "{o:?}");
        let want = Point3::new(at[0], at[1], at[2]);
        // A tangent's place along the line is good to sqrt(tol r).
        assert!(
            (p - want).length() <= 4.0 * (TOL * 1.0f64).sqrt(),
            "{o:?}: {p:?}"
        );
    }
}

/// The pin's `a_surface_along_the_line_just_past_the_tolerance_is_excluded` (#36091): a line
/// along the exact rational cylinder's axis, 1.05 to 2 tolerances outside it at the seam and
/// at 45 degrees, meets nothing, in fewer than the pin's 10 000 boxes; half a tolerance out it
/// is not called clear.
#[test]
fn a_line_along_the_cylinder_just_past_the_tolerance_meets_nothing() {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cyl: Surface = Cylinder::new(f, Length::from_mm(1.0), Sense::Forward)
        .unwrap()
        .into();
    let se = bounds(&cyl, 5.0);
    let s = Surface::from(cyl.to_nurbs(&se).unwrap());
    let ce = Extent1d::new(0.0, 3.0).unwrap();
    let half = core::f64::consts::FRAC_1_SQRT_2;
    for gap in [1.05, 1.2, 2.0] {
        let r = 1.0 + gap * TOL;
        for (x, y) in [(r, 0.0), (r * half, r * half)] {
            let c = line([x, y, -1.0], [0.0, 0.0, 1.0]);
            let mut budget = Budget::new(10_000);
            let got = intersect_curve(&c, &ce, &s, &se, zone(), &mut budget, &Stop::new());
            assert!(
                matches!(&got, Ok(h) if h.is_empty()),
                "gap {gap} at ({x}, {y}): {got:?}"
            );
        }
    }
    let h = (1.0 + 0.5 * TOL) * half;
    let got = hits(&line([h, h, -1.0], [0.0, 0.0, 1.0]), &ce, &s, &se);
    assert!(!matches!(&got, Ok(h) if h.is_empty()), "{got:?}");
}

/// A big circle grazing a cylinder on an oblique axis, a hair inside its extent's edge
/// (PT45d): the feet move along the ruling, which an axis-aligned box of the curve spreads
/// over both foot rows, so the foot proof failed and the search came back `Undecided`.
/// Within `tol` of the surface it touches once, a certified tangent; past `tol`, not at all.
#[test]
fn a_circle_grazing_an_oblique_cylinder_within_tol_touches_it_once() {
    for axis in [Vec3::new(1.0, 2.0, 3.0), Vec3::new(0.3, -1.0, 0.8)] {
        let z = axis * (1.0 / axis.length());
        let x0 = Vec3::new(1.0, 0.0, 0.0);
        let xd = x0 - z * x0.dot(z);
        let xd = xd * (1.0 / xd.length());
        let yd = z.cross(xd);
        let f = Frame::new(Point3::new(0.0, 0.0, 0.0), z, xd).unwrap();
        for rad in [1.0, 4.17] {
            let cyl: Surface = Cylinder::new(f, Length::from_mm(rad), Sense::Forward)
                .unwrap()
                .into();
            let se = Extent2d::from_bounds(0.0, 0.0, TAU, 1.0).unwrap();
            let s = Surface::from(cyl.to_nurbs(&se).unwrap());
            for (a, big) in [(0.7, 22.5), (0.26, 22.5), (0.7, 5.0)] {
                for (gap, want) in [(0.0, 1), (0.5e-6, 1), (0.9e-6, 1), (1.1e-6, 0), (2e-6, 0)] {
                    // The circle's plane holds the axis; it touches (or misses by `gap`)
                    // at height 1e-6, just inside v = 0.
                    let (c, sn) = (fmath::cos(a), fmath::sin(a));
                    let out = xd * c + yd * sn;
                    let centre = Point3::new(0.0, 0.0, 0.0) + z * 1e-6 + out * (rad + gap + big);
                    let frame = Frame::new(centre, xd * (-sn) + yd * c, out * -1.0).unwrap();
                    let circle: Curve = Circle::new(frame, Length::from_mm(big), Sense::Forward)
                        .unwrap()
                        .into();
                    let ce = Extent1d::new(-0.3, 0.2).unwrap();
                    let got = points(&hits(&circle, &ce, &s, &se).unwrap());
                    let at = format!("{axis:?} {rad} {a} {big} {gap}");
                    assert_eq!(got.len(), want, "{at}: {got:?}");
                    if let Some(&(_, p, contact)) = got.first() {
                        assert_eq!(contact, Contact::Tangent, "{at}");
                        let touch = Point3::new(0.0, 0.0, 0.0) + z * 1e-6 + out * rad;
                        // A tangent's place along the curve is good to sqrt(tol r).
                        assert!(
                            (p - touch).length() <= 4.0 * (TOL * big).sqrt(),
                            "{at}: {p:?}"
                        );
                    }
                }
            }
        }
    }
}

/// A big circle tangent to the exact rational cylinder on the edge of its extent, moving
/// across that edge (fillets case 14755, PT45c): the curve grazes the surface where the
/// feet move faster over a box's `t` than the box is wide, and the hit is a tangent at the
/// touching point, not `Undecided`.
#[test]
fn a_circle_grazing_the_cylinder_on_its_edge_touches_it_once() {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cyl: Surface = Cylinder::new(f, Length::from_mm(1.0), Sense::Forward)
        .unwrap()
        .into();
    let se = Extent2d::from_bounds(0.0, 0.0, TAU, 1.0).unwrap();
    let s = Surface::from(cyl.to_nurbs(&se).unwrap());
    // A circle of radius `big` in the plane through the axis at angle `a`, centred
    // `1 + big` out at height 0: it touches the cylinder only at (cos a, sin a, 0), on the
    // edge v = 0, moving along the ruling (up the cylinder).
    for (a, big) in [(0.7, 22.5), (2.0, 22.5), (0.7, 5.0)] {
        let (c, sn) = (fmath::cos(a), fmath::sin(a));
        let out = Vec3::new(c, sn, 0.0);
        let centre = Point3::new(0.0, 0.0, 0.0) + out * (1.0 + big);
        let frame = Frame::new(centre, Vec3::new(-sn, c, 0.0), out * -1.0).unwrap();
        let circle: Curve = Circle::new(frame, Length::from_mm(big), Sense::Forward)
            .unwrap()
            .into();
        // The touch is at angle 0; the extent runs past it either way.
        let ce = Extent1d::new(-0.3, 0.2).unwrap();
        let got = points(&hits(&circle, &ce, &s, &se).unwrap());
        assert_eq!(got.len(), 1, "{a} {big}: {got:?}");
        let (_, p, contact) = got[0];
        assert_eq!(contact, Contact::Tangent, "{a} {big}");
        let want = Point3::new(c, sn, 0.0);
        // A tangent's place along the curve is good to sqrt(tol r).
        assert!(
            (p - want).length() <= 4.0 * (TOL * big).sqrt(),
            "{a} {big}: {p:?}"
        );
    }
}

/// The exact rational cylinder of radius 1 about the z axis over `[0, 2 pi] x [0, 3]`, and the
/// arc of radius `big` in the plane `z = h` centred `1 + big` out at angle `a`: it touches the
/// cylinder at `(cos a, sin a, h)` at order 2, inside the extent for `h >= 0`, the touch at the
/// arc's parameter 0 with the arc's extent running past it either way.
fn arc_at_bottom_edge(a: f64, big: f64, h: f64) -> (Curve, Extent1d, Surface, Extent2d) {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cyl: Surface = Cylinder::new(f, Length::from_mm(1.0), Sense::Forward)
        .unwrap()
        .into();
    let se = Extent2d::from_bounds(0.0, 0.0, TAU, 3.0).unwrap();
    let s = Surface::from(cyl.to_nurbs(&se).unwrap());
    let (c, sn) = (fmath::cos(a), fmath::sin(a));
    let out = Vec3::new(c, sn, 0.0);
    let centre = Point3::new(0.0, 0.0, h) + out * (1.0 + big);
    let frame = Frame::new(centre, Vec3::new(0.0, 0.0, 1.0), out * -1.0).unwrap();
    let circle: Curve = Circle::new(frame, Length::from_mm(big), Sense::Forward)
        .unwrap()
        .into();
    (circle, Extent1d::new(-0.3, 0.2).unwrap(), s, se)
}

/// An arc in the plane of a cylinder's bottom edge, tangent to it there at order 2 (the
/// section of a round meeting a traced wall along the wall's bottom edge, PF2008), moved `h`
/// across the extent's side `v = 0` by far less than the coincidence: the truth is one tangent
/// touch at `(cos a, sin a, h)` for every `h`, whichever way the feet round across the side. A
/// foot within the side's band is kept (PF2008), and the run ends at the edge only where its
/// feet go on past the side, so at and below the side it is one Tangent too, not an overlap
/// about the touch (PF2048). A tolerance and more below the side, it misses the wall.
#[test]
fn an_arc_touching_a_wall_along_its_bottom_edge_touches_it_once() {
    for a in [0.7, 2.0] {
        for big in [5.0, 0.6] {
            let want = |h: f64| Point3::new(fmath::cos(a), fmath::sin(a), h);
            // A tangent's place along the curve is good to sqrt(tol r).
            let near = 4.0 * (TOL * big).sqrt();
            for h in [1e-17, 1e-12, 0.0, -1e-17, -1e-12, -1e-9] {
                let (circle, ce, s, se) = arc_at_bottom_edge(a, big, h);
                let got = points(&hits(&circle, &ce, &s, &se).unwrap());
                assert_eq!(got.len(), 1, "{a} {big} {h}: {got:?}");
                let (_, p, contact) = got[0];
                assert_eq!(contact, Contact::Tangent, "{a} {big} {h}");
                assert!((p - want(h)).length() <= near, "{a} {big} {h}: {p:?}");
            }
            let (circle, ce, s, se) = arc_at_bottom_edge(a, big, -3.0 * TOL);
            let got = hits(&circle, &ce, &s, &se).unwrap();
            assert!(got.is_empty(), "{a} {big} below: {got:?}");
        }
    }
}

/// The image of a cylinder over a uv box rounded a few ulps past the turn (a face's box, as
/// the Boolean's NURBS twins take it): a line through the seam crosses it at the radius on
/// both sides, not `Undecided` at a sliver patch past the seam (BO23b).
#[test]
fn a_line_through_the_seam_of_a_box_rounded_past_the_turn_crosses_it() {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cyl: Surface = Cylinder::new(f, Length::from_mm(2.0), Sense::Forward)
        .unwrap()
        .into();
    let b = bounds(&cyl, 6.0);
    let u = b.x_interval();
    let se = Extent2d::from_bounds(u.min(), -6.0, u.max() + 2e-14, 6.0).unwrap();
    let s = Surface::from(cyl.to_nurbs(&se).unwrap());
    let ce = Extent1d::new(0.0, 1.0).unwrap();
    let got = points(&hits(&line([-6.0, 0.0, 1.5], [12.0, 0.0, 0.0]), &ce, &s, &se).unwrap());
    assert_eq!(got.len(), 2, "{got:?}");
    for ((t, p, contact), w) in got.iter().zip([1.0 / 3.0, 2.0 / 3.0]) {
        assert_eq!(*contact, Contact::Crossing);
        assert!((t - w).abs() * 12.0 <= 4.0 * TOL, "{t} vs {w}");
        assert!((fmath::hypot(p.x, p.y) - 2.0).abs() <= 4.0 * TOL, "{p:?}");
    }
}

/// `z = u v` over the unit square: the hyperbolic paraboloid, straight along each parameter.
fn saddle() -> NurbsSurface<3> {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 1.0],
    ];
    NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), None).unwrap()
}

#[test]
fn a_line_along_a_ruling_of_a_bilinear_patch_overlaps_it() {
    let s = Surface::from(saddle());
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    // The ruling u = 0.4: (0.4, v, 0.4 v) for v in [0, 1], at t = v.
    let c = line([0.4, 0.0, 0.0], [0.0, 1.0, 0.4]);
    let got = hits(&c, &Extent1d::new(-1.0, 2.0).unwrap(), &s, &se).unwrap();
    let [CurveSurfaceHit::Overlap { t }] = got.as_slice() else {
        panic!("{got:?}");
    };
    let len = (1.0f64 + 0.16).sqrt();
    assert!(t.min().abs() * len <= 4.0 * TOL, "{t:?}");
    assert!((t.max() - 1.0).abs() * len <= 4.0 * TOL, "{t:?}");
    // Clipped by the curve's own extent.
    let got = hits(&c, &Extent1d::new(0.25, 0.5).unwrap(), &s, &se).unwrap();
    assert_eq!(
        got,
        vec![CurveSurfaceHit::Overlap {
            t: Extent1d::new(0.25, 0.5).unwrap()
        }]
    );
    // A line across the saddle crosses it once: z = 0.5 over (u, 0.6) meets u v at u = 5/6.
    let c = line([0.0, 0.6, 0.5], [1.0, 0.0, 0.0]);
    let got = points(&hits(&c, &Extent1d::new(-1.0, 2.0).unwrap(), &s, &se).unwrap());
    assert_eq!(got.len(), 1, "{got:?}");
    assert!((got[0].0 - 5.0 / 6.0).abs() <= 4.0 * TOL);
}

/// Row PF2414: a crossing a rounding past a side of the extent, read in the uv, is on that
/// side, as a foot there is (PF2008). A vertical line through the saddle at `u = 1/2` and
/// `v = 1 + d` crosses `z = u v` at `z = (1 + d) / 2`: with `d` 1e-12 the root Krawczyk
/// proves lies past the side `v = 1` by `d`, within the side's coincidence, and is the
/// crossing at the side (two coils' boundary edges crossing on each other's faces); with
/// `d` 1e-3 it is past the face and not met.
#[test]
fn a_crossing_a_rounding_past_a_side_is_on_the_side() {
    let s = Surface::from(saddle());
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let ce = Extent1d::new(-1.0, 2.0).unwrap();
    let d = 1e-12;
    let c = line([0.5, 1.0 + d, 0.0], [0.0, 0.0, 1.0]);
    let got = hits(&c, &ce, &s, &se).unwrap();
    let [CurveSurfaceHit::Point { t, uv, point, .. }] = got.as_slice() else {
        panic!("{got:?}");
    };
    assert!((t - 0.5 * (1.0 + d)).abs() <= 4.0 * TOL, "{t}");
    assert_eq!(uv.y, 1.0, "{uv:?}");
    assert!((uv.x - 0.5).abs() <= 4.0 * TOL, "{uv:?}");
    assert!((point.z - 0.5).abs() <= 4.0 * TOL, "{point:?}");
    let c = line([0.5, 1.0 + 1e-3, 0.0], [0.0, 0.0, 1.0]);
    let got = hits(&c, &ce, &s, &se).unwrap();
    assert!(got.is_empty(), "{got:?}");
}

#[test]
fn a_circle_crosses_the_sphere_twice() {
    let (c, r) = (Point3::new(0.0, 0.0, 0.0), 1.0);
    let (s, se) = sphere(c, r);
    // In the plane y = 0.2, radius 1 about (1, 0.2, 0): it crosses x^2 + z^2 = 0.96 where
    // (x - 1)^2 + z^2 = 1, at x = 0.48.
    let f = Frame::new(
        Point3::new(1.0, 0.2, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let circle: Curve = Circle::new(f, Length::from_mm(1.0), Sense::Forward)
        .unwrap()
        .into();
    let got = points(&hits(&circle, &Extent1d::new(0.0, TAU).unwrap(), &s, &se).unwrap());
    assert_eq!(got.len(), 2, "{got:?}");
    for (_, p, contact) in got {
        assert_eq!(contact, Contact::Crossing);
        assert!((p.x - 0.48).abs() <= 4.0 * TOL, "{p:?}");
        assert!(
            (p.distance(Point3::new(0.0, 0.0, 0.0)) - r).abs() <= 4.0 * TOL,
            "{p:?}"
        );
    }
}

#[test]
fn the_budget_and_stop_end_the_search() {
    let (s, se) = sphere(Point3::new(0.0, 0.0, 0.0), 1.0);
    let c = line([-3.0, 0.1, 0.2], [1.0, 0.05, 0.02]);
    let ce = Extent1d::new(-10.0, 10.0).unwrap();
    let mut budget = Budget::new(3);
    let e = intersect_curve(&c, &ce, &s, &se, zone(), &mut budget, &Stop::new()).unwrap_err();
    assert!(matches!(e, SurfaceError::Exhausted(_)), "{e:?}");
    let stop = Stop::new();
    stop.set();
    let e = intersect_curve(&c, &ce, &s, &se, zone(), &mut Budget::unlimited(), &stop).unwrap_err();
    assert_eq!(e, SurfaceError::Stopped);
    // The same bits under any budget that lets it finish.
    let mut free = Budget::unlimited();
    let want = intersect_curve(&c, &ce, &s, &se, zone(), &mut free, &Stop::new()).unwrap();
    let used = free.used();
    assert_eq!(want.len(), 2);
    for limit in [used, used + 1, 10 * used] {
        let got = intersect_curve(
            &c,
            &ce,
            &s,
            &se,
            zone(),
            &mut Budget::new(limit),
            &Stop::new(),
        )
        .unwrap();
        assert_eq!(got, want);
    }
    let e = intersect_curve(
        &c,
        &ce,
        &s,
        &se,
        zone(),
        &mut Budget::new(used - 1),
        &Stop::new(),
    )
    .unwrap_err();
    assert!(matches!(e, SurfaceError::Exhausted(_)), "{e:?}");
}

/// The exact sphere's poles are sides of its net that are one point. A line through one
/// crosses there once, at any lean short of the tangent plane.
#[test]
fn a_line_through_a_pole_crosses_there_once() {
    for c in [Point3::new(0.0, 0.0, 0.0), Point3::new(0.3, -0.2, 0.1)] {
        let (s, se) = sphere(c, 1.0);
        let ce = Extent1d::new(-3.0, 3.0).unwrap();
        for d in [
            [0.0, 0.0, 1.0],
            [0.3, 0.1, 1.0],
            [-1.0, 0.0, 0.5],
            [1.0, 1.0, -0.01],
        ] {
            let o = [c.x, c.y, c.z + 1.0];
            let got = points(&hits(&line(o, d), &ce, &s, &se).unwrap());
            let want = roots(o, d, c, 1.0).unwrap();
            assert_eq!(got.len(), 2, "{d:?}: {got:?}");
            for ((t, p, contact), w) in got.iter().zip(want) {
                assert_eq!(*contact, Contact::Crossing, "{d:?}");
                assert!((t - w).abs() <= 4.0 * TOL, "{d:?}: {t} {w}");
                assert!(((*p - c).length() - 1.0).abs() <= 4.0 * TOL, "{d:?}: {p:?}");
            }
        }
    }
}

/// A line beside the pole by more than the tolerance is met where it meets the sphere, not at
/// the pole.
#[test]
fn a_line_beside_a_pole_is_not_met_there() {
    let c = Point3::new(0.0, 0.0, 0.0);
    let (s, se) = sphere(c, 1.0);
    let ce = Extent1d::new(-3.0, 3.0).unwrap();
    for off in [1e-5, 1e-3, 0.1] {
        let (o, d) = ([off, 0.3 * off, 0.0], [0.0, 0.0, 1.0]);
        let got = points(&hits(&line(o, d), &ce, &s, &se).unwrap());
        assert_eq!(got.len(), 2, "{off}: {got:?}");
        for ((_, p, _), w) in got.iter().zip([-1.0, 1.0]) {
            let z = w * (1.0 - 1.09 * off * off).sqrt();
            assert!(
                (*p - Point3::new(o[0], o[1], z)).length() <= TOL,
                "{off}: {p:?}"
            );
        }
    }
}

/// A line in the tangent plane at the pole touches the sphere there: undecided, or one tangent,
/// never a crossing and never clear.
#[test]
fn a_line_touching_a_pole_is_no_crossing() {
    let (s, se) = sphere(Point3::new(0.0, 0.0, 0.0), 1.0);
    let ce = Extent1d::new(-3.0, 3.0).unwrap();
    match hits(&line([0.0, 0.0, 1.0], [1.0, 0.4, 0.0]), &ce, &s, &se) {
        Ok(h) => {
            let got = points(&h);
            assert_eq!(got.len(), 1, "{got:?}");
            assert_eq!(got[0].2, Contact::Tangent, "{got:?}");
        }
        Err(e) => assert!(matches!(e, SurfaceError::Undecided { .. }), "{e:?}"),
    }
}

/// The exact cone's apex is a side of its net that is one point. A line out of the apex,
/// square to the axis, meets the cone there only: the curve is near the sheet only about the
/// apex, and that stretch holds the line's end, so it is one crossing at that end (the
/// pin's answer on the NURB, `Surface::base_global_line_intersect_from`).
#[test]
fn a_line_out_of_a_cones_apex_square_to_its_axis_crosses_at_its_end() {
    for (c, lean) in [
        (Point3::new(0.0, 0.0, 0.0), 0.25),
        (Point3::new(0.3, -0.2, 0.1), 0.6),
    ] {
        let f = Frame::new(c, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let cone = Cone::new(f, Length::from_mm(0.0), lean, Sense::Forward).unwrap();
        let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 2.0).unwrap();
        let s = Surface::from(Surface::from(cone).to_nurbs(&se).unwrap());
        let o = [c.x, c.y, c.z];
        for d in [[1.0, 0.4, 0.0], [-0.3, 1.0, 0.0]] {
            for (ce, end) in [
                (Extent1d::new(-3.0, 0.0).unwrap(), 0.0),
                (Extent1d::new(0.0, 2.0).unwrap(), 0.0),
            ] {
                let got = points(&hits(&line(o, d), &ce, &s, &se).unwrap());
                assert_eq!(got.len(), 1, "{lean} {d:?} {ce:?}: {got:?}");
                let (t, p, contact) = got[0];
                assert_eq!(contact, Contact::Crossing, "{lean} {d:?} {ce:?}");
                assert!((t - end).abs() <= TOL, "{lean} {d:?} {ce:?}: {t}");
                assert!((p - c).length() <= TOL, "{p:?}");
            }
        }
    }
}

/// A line ending at the exact cone's apex along the line of one of its generators, from the
/// apex's other side (the other nappe of the double cone): it meets the sheet only at the apex,
/// arriving along a meridian, where the polar bound has no sine. The sides of the meeting decide
/// it instead: one crossing at the line's end (rig 23057: a profile circle running into a
/// revolve's pole as its generator runs on past it; it was undecided).
#[test]
fn a_line_into_a_cones_apex_along_a_generators_line_crosses_at_its_end() {
    for (c, lean) in [
        (Point3::new(0.0, 0.0, 0.0), 0.25),
        (Point3::new(0.3, -0.2, 0.1), 0.6),
    ] {
        let f = Frame::new(c, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let cone = Cone::new(f, Length::from_mm(0.0), lean, Sense::Forward).unwrap();
        let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 2.0).unwrap();
        let s = Surface::from(cone);
        // the generator at u = 0 leaves the apex along `g`
        let g = s.point(Point2::new(0.0, 1.0)) - s.point(Point2::new(0.0, 0.0));
        let s = Surface::from(Surface::from(cone).to_nurbs(&se).unwrap());
        let o = [c.x, c.y, c.z];
        let ce = Extent1d::new(-3.0, 0.0).unwrap();
        let got = points(&hits(&line(o, [g.x, g.y, g.z]), &ce, &s, &se).unwrap());
        assert_eq!(got.len(), 1, "{lean}: {got:?}");
        let (t, p, contact) = got[0];
        assert_eq!(contact, Contact::Crossing, "{lean}");
        assert!(t.abs() <= TOL, "{lean}: {t}");
        assert!((p - c).length() <= TOL, "{p:?}");
    }
}

/// A circle about the sphere's centre, in a plane tilted to its axis, keeps the one distance
/// from it all the way round: clear of it for little work, and never read as clear where that
/// distance is within the tolerance.
#[test]
fn a_circle_beside_the_sphere_is_clear_for_little_work() {
    let c = Point3::new(1.0, 2.0, 3.0);
    let (s, se) = sphere(c, 81.0);
    let round = Extent1d::new(0.0, TAU).unwrap();
    let about = |r: f64| -> Curve {
        let f = Frame::new(c, Vec3::new(0.3, -0.2, 1.0), Vec3::new(1.0, 0.1, 0.0)).unwrap();
        Circle::new(f, Length::from_mm(r), Sense::Forward)
            .unwrap()
            .into()
    };
    // Without the drop along the normal, 3 mm beside takes over 21 000 units.
    for (gap, work) in [(3.0, 16_000), (-3.0, 16_000), (0.1, 60_000)] {
        let mut b = Budget::new(work);
        let h = intersect_curve(
            &about(81.0 - gap),
            &round,
            &s,
            &se,
            zone(),
            &mut b,
            &Stop::new(),
        );
        assert_eq!(h.unwrap(), [], "gap {gap}");
    }
    let mut b = Budget::new(200_000);
    let h = intersect_curve(
        &about(81.0 - 0.5 * TOL),
        &round,
        &s,
        &se,
        zone(),
        &mut b,
        &Stop::new(),
    );
    assert!(!matches!(h, Ok(h) if h.is_empty()));
}

/// Degree 2 in u, 1 in v (two spans, knot 0.5): the boundary `u = 0` is the polyline
/// `(0, 0, 0) (1, 0, 0) (2, 0.5, 0)`; rational with weights 3 and 2 on interior points.
fn strip(rational: bool) -> NurbsSurface<3> {
    let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let points = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [2.0, 0.5, 0.0],
        [0.0, 1.0, 1.0],
        [1.0, 1.0, 1.0],
        [2.0, 1.5, 1.0],
        [0.0, 2.0, 0.0],
        [1.0, 2.0, 0.0],
        [2.0, 2.5, 0.0],
    ];
    let weights = rational
        .then(|| Net::new(3, 3, vec![1.0, 3.0, 1.0, 2.0, 2.0, 2.0, 1.0, 1.0, 1.0]).unwrap());
    NurbsSurface::new(u, v, Net::new(3, 3, points).unwrap(), weights).unwrap()
}

#[test]
fn a_line_along_a_straight_boundary_span_overlaps_it_with_no_search() {
    for rational in [false, true] {
        let s = Surface::from(strip(rational));
        let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        // Along the first span, (0.2 + t, 0, 0).
        let first = (
            line([0.2, 0.0, 0.0], [1.0, 0.0, 0.0]),
            Extent1d::new(0.0, 0.6),
        );
        // Along the second, slanted span, (1 + t, 0.5 t, 0).
        let second = (
            line([1.0, 0.0, 0.0], [1.0, 0.5, 0.0]),
            Extent1d::new(0.1, 0.9),
        );
        for (c, ce) in [first, second] {
            let ce = ce.unwrap();
            let mut budget = Budget::new(0);
            let got = intersect_curve(&c, &ce, &s, &se, zone(), &mut budget, &Stop::new());
            assert_eq!(got.unwrap(), vec![CurveSurfaceHit::Overlap { t: ce }]);
            assert_eq!(budget.used(), 0);
        }
    }
}

#[test]
fn a_line_off_the_boundary_or_outside_the_extent_is_no_overlap() {
    let s = Surface::from(strip(false));
    let overlaps = |c: &Curve, se: &Extent2d| {
        let ce = Extent1d::new(0.0, 0.6).unwrap();
        let got = hits(c, &ce, &s, se).unwrap();
        got.iter()
            .any(|h| matches!(h, CurveSurfaceHit::Overlap { .. }))
    };
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    // 100 tolerances below the boundary, off the surface.
    let below = line([0.2, 0.0, -100.0 * TOL], [1.0, 0.0, 0.0]);
    assert!(!overlaps(&below, &whole));
    // On the boundary, but the face's extent stops short of `u = 0`.
    let on = line([0.2, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let inner = Extent2d::from_bounds(0.1, 0.0, 1.0, 1.0).unwrap();
    assert!(!overlaps(&on, &inner));
}

/// The quarter annulus `1 <= r <= 2`, `x, y >= 0` of the plane `z = 0`: a rational quadratic
/// arc in u, straight in v (`r = 1 + v`), its point `i, j` raised by `lift` (row N1a).
fn annulus(lift: Option<(usize, f64)>) -> Surface {
    let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let mut points = vec![
        [1.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [2.0, 2.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 2.0, 0.0],
    ];
    if let Some((i, z)) = lift {
        points[i][2] = z;
    }
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let weights = Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap();
    let points = Net::new(3, 2, points).unwrap();
    Surface::from(NurbsSurface::new(u, v, points, Some(weights)).unwrap())
}

/// The overlaps' ends, after checking that every hit is one.
fn stretches(h: &[CurveSurfaceHit]) -> Vec<[f64; 2]> {
    h.iter()
        .map(|h| match h {
            CurveSurfaceHit::Overlap { t } => [t.min(), t.max()],
            CurveSurfaceHit::Point { .. } => panic!("{h:?}"),
        })
        .collect()
}

fn same(got: &[[f64; 2]], want: &[[f64; 2]]) {
    assert_eq!(got.len(), want.len(), "{got:?} vs {want:?}");
    for (g, w) in got.iter().flatten().zip(want.iter().flatten()) {
        assert!((g - w).abs() <= 4.0 * TOL, "{got:?} vs {want:?}");
    }
}

#[test]
fn a_line_in_a_flat_patch_overlaps_it_where_the_patch_covers_it() {
    let s = annulus(None);
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let on = |o: [f64; 3], d: [f64; 3], a: f64, b: f64| {
        stretches(&hits(&line(o, d), &Extent1d::new(a, b).unwrap(), &s, &se).unwrap())
    };
    // y = 0.5: in over the inner arc, out over the outer one.
    let (lo, hi) = (0.75f64.sqrt(), 3.75f64.sqrt());
    same(
        &on([0.0, 0.5, 0.0], [1.0, 0.0, 0.0], -1.0, 3.0),
        &[[lo, hi]],
    );
    // From inside the patch out of it, and wholly inside.
    same(
        &on([0.0, 0.5, 0.0], [1.0, 0.0, 0.0], 1.0, 3.0),
        &[[1.0, hi]],
    );
    same(
        &on([0.0, 0.5, 0.0], [1.0, 0.0, 0.0], 1.0, 1.5),
        &[[1.0, 1.5]],
    );
    // x + y = 1.2 crosses both straight sides and the hole: x^2 + (1.2 - x)^2 = 1.
    let half = 0.14f64.sqrt();
    let (a, b) = (0.6 - half, 0.6 + half);
    assert!((a * a + (1.2 - a) * (1.2 - a) - 1.0).abs() < 1e-12);
    same(
        &on([0.0, 1.2, 0.0], [1.0, -1.0, 0.0], -1.0, 2.0),
        &[[0.0, a], [b, 1.2]],
    );
    // Beside the patch, in its plane.
    same(&on([0.0, 3.2, 0.0], [1.0, -1.0, 0.0], -1.0, 4.0), &[]);
    same(&on([0.0, 0.3, 0.0], [1.0, 0.0, 0.0], -1.0, 0.5), &[]);
}

#[test]
fn a_line_in_a_flat_patch_is_cut_by_the_extent() {
    let s = annulus(None);
    // r <= 1.5 only: y = 0.5 leaves where x^2 = 2.
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 0.5).unwrap();
    let c = line([0.0, 0.5, 0.0], [1.0, 0.0, 0.0]);
    let got = hits(&c, &Extent1d::new(-1.0, 3.0).unwrap(), &s, &se).unwrap();
    same(&stretches(&got), &[[0.75f64.sqrt(), 2.0f64.sqrt()]]);
}

#[test]
fn a_line_touching_a_flat_patch_in_its_plane_is_never_read_as_clear() {
    let s = annulus(None);
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let ce = Extent1d::new(-1.0, 4.0).unwrap();
    // x + y = 2 sqrt 2 touches the outer arc from outside; (2, 0) is a corner x = 2 touches.
    for (o, d) in [
        ([0.0, 8.0f64.sqrt(), 0.0], [1.0, -1.0, 0.0]),
        ([2.0, -1.0, 0.0], [0.0, 1.0, 0.0]),
    ] {
        match hits(&line(o, d), &ce, &s, &se) {
            Ok(h) => assert!(!h.is_empty()),
            Err(e) => assert!(matches!(e, SurfaceError::Undecided { .. }), "{e:?}"),
        }
    }
}

#[test]
fn a_line_leaving_a_flat_patch_from_its_side_touches_it_there() {
    let s = annulus(None);
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let r = core::f64::consts::SQRT_2;
    // From the outer arc outwards, from the corner (2, 0) on, and ending at the inner arc.
    for (o, d, at) in [
        ([r, r, 0.0], [1.0, 1.0, 0.0], 0.0),
        ([2.0, 0.0, 0.0], [1.0, -1.0, 0.0], 0.0),
        ([0.0, 0.0, 0.0], [0.5 * r, 0.5 * r, 0.0], 1.0),
    ] {
        let c = line(o, d);
        let got = points(&hits(&c, &Extent1d::new(0.0, 1.0).unwrap(), &s, &se).unwrap());
        let [(t, p, contact)] = got.as_slice() else {
            panic!("{got:?}");
        };
        assert!((t - at).abs() <= 4.0 * TOL, "{got:?}");
        assert!((*p - c.point(at)).length() <= 4.0 * TOL, "{got:?}");
        assert_eq!(*contact, Contact::Tangent);
    }
}

/// A parabola in the plane square to the flat patch through its 45 degree radius, from
/// radius `r0` outwards, rising as `8 s^2` over `[0, 1]`: within the tolerance of the patch's
/// plane for its first `3.5e-4` of `s`, about `1e-3` along.
fn rising(r0: f64) -> Curve {
    let a = r0 * core::f64::consts::FRAC_1_SQRT_2;
    let points = vec![
        [a, a, 0.0],
        [a + 0.5, a + 0.5, 0.0],
        [a + 1.0, a + 1.0, 8.0],
    ];
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    NurbsCurve::new(knots, points, None).unwrap().into()
}

/// A curve leaving a patch from its end on its side, close to the patch's surface continued
/// past that side, touches the patch at its end: its feet are proved past the side wherever
/// it is beyond its end's coincidence (PF2712: a gear's G1 profile edge leaving its vertex
/// over a wall's corner). From a few tolerances inside the side its feet lie on the patch over
/// part of the run, the proof does not close, and the run stays an overlap.
#[test]
fn a_curve_leaving_a_flat_patch_from_its_side_close_to_its_plane_touches_it_at_its_end() {
    let s = annulus(None);
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let ce = Extent1d::new(0.0, 1.0).unwrap();
    let c = rising(2.0);
    let got = points(&hits(&c, &ce, &s, &se).unwrap());
    let [(t, p, contact)] = got.as_slice() else {
        panic!("{got:?}");
    };
    assert!(t.abs() <= 4.0 * TOL, "{got:?}");
    assert!((*p - c.point(0.0)).length() <= 4.0 * TOL, "{got:?}");
    assert_eq!(*contact, Contact::Tangent, "{got:?}");
    let got = hits(&rising(2.0 - 3.0 * TOL), &ce, &s, &se).unwrap();
    let [CurveSurfaceHit::Overlap { t }] = got.as_slice() else {
        panic!("{got:?}");
    };
    assert_eq!(t.min(), 0.0, "{got:?}");
}

/// A round of radius `r` along `x` from 0 to 10, a quarter turn from the flat top `z = 0` it is
/// tangent to at `y = 0` down to `y = r`, `z = -r`, as a net exact in both directions.
fn round_under_a_flat_top(r: f64) -> Surface {
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = [[0.0, 0.0], [r, 0.0], [r, -r]]
        .iter()
        .flat_map(|p| [[0.0, p[0], p[1]], [10.0, p[0], p[1]]])
        .collect();
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let weights = Net::new(3, 2, vec![1.0, 1.0, w, w, 1.0, 1.0]).unwrap();
    NurbsSurface::new(ku, kv, Net::new(3, 2, points).unwrap(), Some(weights))
        .unwrap()
        .into()
}

/// A line on the flat top beside a round that leaves the round's contact line from its end
/// touches the round there, at whatever angle to that line and whichever way it is read (row
/// PF8250: at 41 degrees a cutter's edge is within the tolerance of the round over 1.5
/// tolerances, its feet past the side, and was an overlap that long). One that runs along that
/// line, or starts inside the round, overlaps it as far as it lies on it.
#[test]
fn a_line_on_a_flat_top_leaving_a_rounds_contact_line_touches_the_round_at_its_end() {
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    for r in [1.0, 2.0, 3.0] {
        let s = round_under_a_flat_top(r);
        for angle in [
            90.0, 75.0, 60.0, 50.0, 45.0, 41.0, 35.0, 30.0, 20.0, 10.0_f64,
        ] {
            let (sin, cos) = (
                fmath::sin(angle.to_radians()),
                fmath::cos(angle.to_radians()),
            );
            for x in [3.1, 4.7, 5.0] {
                for (o, d, at) in [
                    ([x, 0.0, 0.0], [cos, -sin, 0.0], 0.0),
                    ([x + cos, -sin, 0.0], [-cos, sin, 0.0], 1.0),
                ] {
                    let c = line(o, d);
                    let got = hits(&c, &Extent1d::new(0.0, 1.0).unwrap(), &s, &se).unwrap();
                    let [CurveSurfaceHit::Point { t, .. }] = got.as_slice() else {
                        panic!("r {r}, {angle} degrees from {x}, end {at}: {got:?}");
                    };
                    assert!((t - at).abs() <= TOL, "r {r}, {angle} from {x}: {got:?}");
                }
            }
        }
        // Each lies on the round from its start for a thousand tolerances and more: a line a
        // tolerance off the contact line only a millimetre on, a parabola tangent to it, and a line
        // that starts a thousandth inside the round, half a tolerance off it at most, and crosses
        // the contact line. `till` is the `t` where it is off the round.
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let bent = vec![[3.0, 0.0, 0.0], [3.5, 0.0, 0.0], [4.0, -0.5, 0.0]];
        let bent = Curve::from(NurbsCurve::new(knots, bent, None).unwrap());
        for (c, till) in [
            (line([3.0, 0.0, 0.0], [4.0, -4.0 * TOL, 0.0]), 0.25),
            (bent, (2.0 * TOL).sqrt()),
            (line([3.0, 0.001, 0.0], [0.75, -0.66, 0.0]), 0.001 / 0.66),
        ] {
            let got = hits(&c, &Extent1d::new(0.0, 1.0).unwrap(), &s, &se).unwrap();
            let [CurveSurfaceHit::Overlap { t }] = got.as_slice() else {
                panic!("r {r}: {got:?}");
            };
            assert_eq!(t.min(), 0.0, "r {r}: {t:?}");
            assert!(
                (t.max() - till).abs() < 0.05 * till,
                "r {r}: {t:?} to {till}"
            );
        }
    }
}

/// A ball of radius 10 kept from `z = -6` up, where it is 8 wide, and a line standing in that rim
/// `off` from it. The line leaves the rim upwards faster than the ball widens, so its end is its
/// nearest point: `off` from the face, met within the tolerance and at no other place, whichever
/// way it is read (row PF8360: at the tolerance less a rounding the call was undecided, where
/// the ball itself is met).
#[test]
fn a_line_standing_in_a_balls_rim_meets_it_at_its_end_up_to_the_tolerance() {
    let (s, se) = sphere(Point3::ORIGIN, 10.0);
    // the v of z = -6 on the net's lower quarter arc
    let rim = 0.5 * (2.0 - 2.0_f64.sqrt());
    let se = Extent2d::from_bounds(se.min().x, rim, se.max().x, se.max().y).unwrap();
    // of a tolerance, the one of the kernel's own bodies with its rounding
    let tol = 1.000_000_003_552_717_3e-5;
    let reach = Resolution::new(Length::from_mm(tol)).unwrap();
    let ce = Extent1d::new(0.0, 6.0).unwrap();
    for x in [
        7.999_999,
        7.999_995,
        7.999_991,
        7.999_990_1,
        7.999_990_01,
        7.999_99,
        7.999_989_9,
        7.999_98,
    ] {
        let off = 8.0 - x;
        for (o, d, end) in [
            ([x, 0.0, -6.0], [0.0, 0.0, 1.0], 0.0),
            ([x, 0.0, 0.0], [0.0, 0.0, -1.0], 6.0),
        ] {
            let c = line(o, d);
            let mut budget = Budget::unlimited();
            let got = intersect_curve(&c, &ce, &s, &se, reach, &mut budget, &Stop::new())
                .unwrap_or_else(|e| panic!("{x} from {end}: {e:?}"));
            if off > tol {
                assert!(got.is_empty(), "{x} from {end}: {got:?}");
                continue;
            }
            let at_end = got.iter().any(|h| match *h {
                CurveSurfaceHit::Point { t, .. } => t == end,
                CurveSurfaceHit::Overlap { t } => t.min() == end || t.max() == end,
            });
            assert!(at_end, "{x} from {end}: {got:?}");
            // `0.8 off + 0.6 t` from the ball, `t` from its end, once its foot is on the face
            let last = (tol - 0.8 * off) / 0.6;
            let last = if last > 0.75 * off {
                last
            } else {
                (tol * tol - off * off).sqrt()
            };
            for h in &got {
                let far = match *h {
                    CurveSurfaceHit::Point { t, .. } => (t - end).abs(),
                    CurveSurfaceHit::Overlap { t } => {
                        (t.min() - end).abs().max((t.max() - end).abs())
                    }
                };
                assert!(
                    far <= last + tol / 32.0,
                    "{x} from {end}: {got:?} past {last}"
                );
            }
        }
    }
}

/// The equator of a ball overlaps the half ball it is the side of over its whole turn, and so does
/// one lifted off that side by a thousandth of the kernel's tolerance, to either side of it, turning
/// either way (row PF8360: on the side line all round, it was asked how it leaves the side at
/// ends it has not, and was undecided). One lifted by two tolerances meets it only from inside.
#[test]
fn a_balls_equator_overlaps_the_half_ball_beside_it_all_the_way_round() {
    let r = 10.0;
    let (s, se) = sphere(Point3::ORIGIN, r);
    let half = Extent2d::from_bounds(se.min().x, 0.5, se.max().x, se.max().y).unwrap();
    let ce = Extent1d::new(0.0, TAU).unwrap();
    let tol = 1e-5;
    for z in [0.0, 1e-3 * tol, -1e-3 * tol, 2.0 * tol, -2.0 * tol] {
        for up in [1.0, -1.0] {
            let f = Frame::new(
                Point3::new(0.0, 0.0, z),
                Vec3::new(0.0, 0.0, up),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let c = Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap();
            let (got, _) = scx_surface::intersect_curve_ranged(
                &c.into(),
                &ce,
                &s,
                &half,
                Resolution::new(Length::from_mm(tol)).unwrap(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("lifted {z}, {up}: {e:?}"));
            if z < -tol {
                assert!(got.is_empty(), "lifted {z}, {up}: {got:?}");
                continue;
            }
            let [CurveSurfaceHit::Overlap { t }] = got.as_slice() else {
                panic!("lifted {z}, {up}: {got:?}");
            };
            assert_eq!((t.min(), t.max()), (0.0, TAU), "lifted {z}, {up}");
        }
    }
}

/// A bore's end circle in the rim of a ball kept from `z = -6` up, where it is 8 wide: `off` inside
/// the rim all the way round, so `off` from the face. It overlaps the face over its whole turn up
/// to the tolerance, and is clear of it past that (row PF8360: at the tolerance less a rounding no
/// enclosure tells, and the search cut it in 160,000 pieces and gave up). Each such answer is the
/// pin's sampled one, and says so.
#[test]
fn a_bore_opening_at_a_balls_rim_overlaps_it_all_round_up_to_the_tolerance() {
    let (s, se) = sphere(Point3::ORIGIN, 10.0);
    let rim = 0.5 * (2.0 - 2.0_f64.sqrt());
    let se = Extent2d::from_bounds(se.min().x, rim, se.max().x, se.max().y).unwrap();
    let reach = Resolution::new(Length::from_mm(1.000_000_003_552_717_3e-5)).unwrap();
    let ce = Extent1d::new(0.0, TAU).unwrap();
    for (radius, on) in [
        (7.999_995, true),
        (7.999_99, true),
        (7.999_989_9, false),
        (7.999_98, false),
    ] {
        let at = Point3::new(0.0, 0.0, -6.0);
        let f = Frame::new(at, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let c = Circle::new(f, Length::from_mm(radius), Sense::Forward).unwrap();
        let (got, sampled) = scx_surface::intersect_curve_ranged(
            &c.into(),
            &ce,
            &s,
            &se,
            reach,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("radius {radius}: {e:?}"));
        if !on {
            assert!(got.is_empty(), "radius {radius}: {got:?}");
            continue;
        }
        let [CurveSurfaceHit::Overlap { t }] = got.as_slice() else {
            panic!("radius {radius}: {got:?}");
        };
        assert_eq!((t.min(), t.max()), (0.0, TAU), "radius {radius}");
        assert!(sampled, "radius {radius}");
    }
}

/// A circle just past the side of a half ball lies along it however big the ball: at radius 100
/// and more the certified search had too long a curve to cut, a five hundredth of the tolerance
/// past the side as at half of it (row PF8360). Two tolerances past, it is clear.
#[test]
fn a_circle_just_past_the_side_of_a_big_half_ball_overlaps_it() {
    let tol = 1e-5;
    for r in [100.0, 1000.0] {
        let (s, se) = sphere(Point3::ORIGIN, r);
        let half = Extent2d::from_bounds(se.min().x, 0.5, se.max().x, se.max().y).unwrap();
        for (past, on) in [(0.002, true), (0.5, true), (2.0, false)] {
            let at = Point3::new(0.0, 0.0, -past * tol);
            let f = Frame::new(at, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
            let c = Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap();
            let (got, _) = scx_surface::intersect_curve_ranged(
                &c.into(),
                &Extent1d::new(0.0, TAU).unwrap(),
                &s,
                &half,
                Resolution::new(Length::from_mm(tol)).unwrap(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("radius {r}, {past} past: {e:?}"));
            match got.as_slice() {
                [CurveSurfaceHit::Overlap { t }] if on => {
                    assert_eq!((t.min(), t.max()), (0.0, TAU), "radius {r}, {past} past");
                }
                [] if !on => {}
                _ => panic!("radius {r}, {past} past: {got:?}"),
            }
        }
    }
}

/// A caller that takes no sampled answer keeps the search's proof of a circle just past the side of
/// a half ball: the check that would answer it by samples leaves it alone (row PF8360).
#[test]
fn a_circle_just_past_a_side_is_proved_on_it_where_no_samples_are_taken() {
    let (s, se) = sphere(Point3::ORIGIN, 10.0);
    let half = Extent2d::from_bounds(se.min().x, 0.5, se.max().x, se.max().y).unwrap();
    let at = Point3::new(0.0, 0.0, -2e-8);
    let f = Frame::new(at, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let c = Circle::new(f, Length::from_mm(10.0), Sense::Forward).unwrap();
    let got = scx_surface::curve_on_surface(
        &c.into(),
        &Extent1d::new(0.0, TAU).unwrap(),
        &s,
        &half,
        Resolution::new(Length::from_mm(1e-5)).unwrap(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let scx_surface::OnSurface::Isolated(t) = got else {
        panic!("{got:?}");
    };
    assert_eq!(t.len(), 1, "{t:?}");
    assert_eq!((t[0].min(), t[0].max()), (0.0, TAU));
}

/// A great circle of a ball tilted out of the equator crosses the side of the half ball above it
/// and comes back: it overlaps that half for the half turn it is above, `|t| <= pi / 2` from its
/// highest point, and not over the rest (row PF8360: a foot stopped on the side is no hit where
/// the curve has gone).
#[test]
fn a_great_circle_that_leaves_a_half_ball_and_returns_overlaps_it_where_it_is_on_it() {
    let (s, se) = sphere(Point3::ORIGIN, 10.0);
    let half = Extent2d::from_bounds(se.min().x, 0.5, se.max().x, se.max().y).unwrap();
    let ce = Extent1d::new(0.0, TAU).unwrap();
    for tilt in [0.1, 0.5_f64] {
        let (sin, cos) = (fmath::sin(tilt), fmath::cos(tilt));
        let (z, x) = (Vec3::new(-sin, 0.0, cos), Vec3::new(cos, 0.0, sin));
        let f = Frame::new(Point3::ORIGIN, z, x).unwrap();
        let c = Circle::new(f, Length::from_mm(10.0), Sense::Forward).unwrap();
        let (got, _) = scx_surface::intersect_curve_ranged(
            &c.into(),
            &ce,
            &s,
            &half,
            Resolution::new(Length::from_mm(1e-5)).unwrap(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap_or_else(|e| panic!("tilt {tilt}: {e:?}"));
        // one run across the circle's start is given on past the turn
        let on = |at: f64| {
            got.iter().any(|h| match h {
                CurveSurfaceHit::Overlap { t } => [at, at + TAU]
                    .iter()
                    .any(|&at| t.min() <= at && at <= t.max()),
                CurveSurfaceHit::Point { .. } => false,
            })
        };
        for i in 0..64 {
            let t = TAU * (f64::from(i) + 0.5) / 64.0;
            assert_eq!(on(t), fmath::cos(t) > 0.0, "tilt {tilt} at {t}: {got:?}");
        }
    }
}

#[test]
fn a_line_along_a_straight_side_of_a_flat_patch_overlaps_it_between_its_ends() {
    let s = annulus(None);
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    // The side y = 0 runs from x = 1 to x = 2, and the line on it or half a tolerance off.
    for y in [0.0, 0.5 * TOL, -0.5 * TOL] {
        for (a, b, want) in [
            (-1.0, 3.0, [1.0, 2.0]),
            (1.5, 3.0, [1.5, 2.0]),
            (0.5, 1.5, [1.0, 1.5]),
        ] {
            let c = line([0.0, y, 0.0], [1.0, 0.0, 0.0]);
            let got = hits(&c, &Extent1d::new(a, b).unwrap(), &s, &se).unwrap();
            same(&stretches(&got), &[want]);
        }
    }
    // Four tolerances outside it, the line is clear.
    let c = line([0.0, -4.0 * TOL, 0.0], [1.0, 0.0, 0.0]);
    let got = hits(&c, &Extent1d::new(1.2, 3.0).unwrap(), &s, &se).unwrap();
    assert_eq!(got, vec![]);
}

#[test]
fn a_line_out_of_the_plane_or_a_bent_patch_is_searched_as_before() {
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let ce = Extent1d::new(-1.0, 3.0).unwrap();
    // 100 tolerances above the patch, and through it.
    let above = line([0.0, 0.5, 100.0 * TOL], [1.0, 0.0, 0.0]);
    assert_eq!(hits(&above, &ce, &annulus(None), &se).unwrap(), vec![]);
    let through = line([1.0, 1.0, -0.5], [0.0, 0.0, 1.0]);
    let got = points(&hits(&through, &ce, &annulus(None), &se).unwrap());
    assert_eq!(got.len(), 1, "{got:?}");
    assert!((got[0].0 - 0.5).abs() <= 4.0 * TOL);
    // One outer corner raised: the line in z = 0 is on the patch at no stretch.
    let got = hits(
        &line([0.0, 0.5, 0.0], [1.0, 0.0, 0.0]),
        &ce,
        &annulus(Some((5, 0.5))),
        &se,
    );
    assert!(
        !matches!(&got, Ok(h) if h.iter().any(|h| matches!(h, CurveSurfaceHit::Overlap { .. }))),
        "{got:?}"
    );
}

/// A ruled sheet over the polyline `(0, -3), (0, 4), (5, 7)` swept along `z` over `[0, 10]`
/// (degree 1 in `u`, a crease at `u = 1`), its first patch on the plane `x = 0`.
fn creased_sheet() -> NurbsSurface<3> {
    let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = [[0.0, -3.0], [0.0, 4.0], [5.0, 7.0]]
        .iter()
        .flat_map(|p| [[p[0], p[1], 0.0], [p[0], p[1], 10.0]])
        .collect();
    NurbsSurface::new(ku, kv, Net::new(3, 2, points).unwrap(), None).unwrap()
}

/// PF1075: a line on the sheet's first patch up to its crease leaves the surface there as at
/// the extent's edge, so it overlaps the patch from the extent's edge (or its own end) to the
/// crease, where it read as a tangent point at the turn; a line through the crease alone,
/// across both patches, is one crossing there.
#[test]
fn a_line_on_a_patch_up_to_its_crease_overlaps_it_to_the_crease() {
    let s = Surface::from(creased_sheet());
    let se = Extent2d::from_bounds(0.0, 0.0, 2.0, 1.0).unwrap();
    // (0, t, 1): on the first patch for t in [-3, 4].
    let c = line([0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    for (ce, lo) in [((-5.0, 10.0), -3.0), ((0.0, 10.0), 0.0)] {
        let got = hits(&c, &Extent1d::new(ce.0, ce.1).unwrap(), &s, &se).unwrap();
        let [CurveSurfaceHit::Overlap { t }] = got.as_slice() else {
            panic!("{ce:?}: {got:?}");
        };
        assert!((t.min() - lo).abs() <= 4.0 * TOL, "{t:?}");
        assert!((t.max() - 4.0).abs() <= 4.0 * TOL, "{t:?}");
    }
    // (t, 4, 1): through the crease, square to the first patch and oblique to the second.
    let c = line([0.0, 4.0, 1.0], [1.0, 0.0, 0.0]);
    let got = points(&hits(&c, &Extent1d::new(-2.0, 2.0).unwrap(), &s, &se).unwrap());
    assert_eq!(got.len(), 1, "{got:?}");
    assert!(got[0].0.abs() <= 4.0 * TOL, "{got:?}");
}

/// A cubic profile `(0,0) (1,1) (2,1) (3,0)` swept along z from 0 to 5 (degree 1 along v).
fn extruded_wall() -> (Surface, Extent2d) {
    let mut points = Vec::new();
    for [x, y] in [[0.0, 0.0], [1.0, 1.0], [2.0, 1.0], [3.0, 0.0]] {
        for z in [0.0, 5.0] {
            points.push([x, y, z]);
        }
    }
    let n = NurbsSurface::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(4, 2, points).unwrap(),
        None,
    )
    .unwrap();
    let se = n.domain();
    (Surface::from(n), se)
}

/// `PF1282`: a line along an extruded wall's sweep, through the profile's end (the patch's
/// straight side) or its middle, lies on the wall over the wall's height only (z 0..5, t 5..10
/// of a line from z = -5), read in the cross-section before any search
/// (`nurbs_hits::extruded`); one beside the profile by more than the tolerance meets nothing.
#[test]
fn a_line_along_an_extruded_wall_lies_on_it_over_its_height() {
    let (s, se) = extruded_wall();
    let ce = Extent1d::new(0.0, 15.0).unwrap();
    for (x, y) in [(0.0, 0.0), (3.0, 0.0), (1.5, 0.75)] {
        let got = hits(&line([x, y, -5.0], [0.0, 0.0, 1.0]), &ce, &s, &se).unwrap();
        match got.as_slice() {
            [CurveSurfaceHit::Overlap { t }] => assert!(
                (t.min() - 5.0).abs() < 1e-9 && (t.max() - 10.0).abs() < 1e-9,
                "{x} {y}: {t:?}"
            ),
            other => panic!("{x} {y}: {other:?}"),
        }
    }
    for (x, y) in [(1.5, 0.75 + 2.0 * TOL), (-1.0, 0.0)] {
        let got = hits(&line([x, y, -5.0], [0.0, 0.0, 1.0]), &ce, &s, &se).unwrap();
        assert!(got.is_empty(), "{x} {y}: {got:?}");
    }
}

/// Row PF1999: the profile of [`extruded_wall`] at a height the wall spans, as a NURBS curve,
/// lies on the wall over all of its range, read in the cross-section before any search
/// (`nurbs_hits::extruded::on_profile`), where the pin's coincidence check left it undecided:
/// the top edge itself, the profile continued past both ends and cut into pieces at extra knots
/// (as a round's continued spine is) asked over the wall's span and over a part of it, and the
/// profile reversed.
#[test]
fn the_profile_of_an_extruded_wall_lies_on_it() {
    let (s, se) = extruded_wall();
    let at = |z: f64| {
        NurbsCurve::new(
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![[0.0, 0.0, z], [1.0, 1.0, z], [2.0, 1.0, z], [3.0, 0.0, z]],
            None,
        )
        .unwrap()
    };
    let on = |c: NurbsCurve<3>, ce: Extent1d| {
        let got = hits(&Curve::Nurbs(c.into()), &ce, &s, &se);
        match got.as_ref().map(Vec::as_slice) {
            Ok([CurveSurfaceHit::Overlap { t }]) => assert_eq!(*t, ce),
            other => panic!("{ce:?}: {other:?}"),
        }
    };
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    on(at(5.0), unit);
    // a top edge above the top by rounding
    on(at(5.0 + 1e-9), unit);
    let continued = at(2.5)
        .extended(Extent1d::new(-0.5, 1.5).unwrap())
        .unwrap()
        .insert_knot(0.25, 3)
        .unwrap()
        .insert_knot(0.5, 3)
        .unwrap();
    on(continued.clone(), unit);
    on(continued, Extent1d::new(0.2, 0.7).unwrap());
    on(at(2.0).reversed(), Extent1d::new(-1.0, 0.0).unwrap());
}

/// The rational ellipse of semi-axes 28.4 and 15.2 about the z axis at height `z` (nine
/// points, four quarter arcs), as rig booleans 6848's plate and ring write their rims (SD36).
fn ellipse_rim(z: f64) -> NurbsCurve<3> {
    let (a, b, w) = (28.4, 15.2, core::f64::consts::FRAC_1_SQRT_2);
    let xy = [
        [a, 0.0],
        [a, b],
        [0.0, b],
        [-a, b],
        [-a, 0.0],
        [-a, -b],
        [0.0, -b],
        [a, -b],
        [a, 0.0],
    ];
    NurbsCurve::new(
        KnotVector::new(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0],
        )
        .unwrap(),
        xy.iter().map(|&[x, y]| [x, y, z]).collect(),
        Some((0..9).map(|i| if i % 2 == 1 { w } else { 1.0 }).collect()),
    )
    .unwrap()
}

/// SD36: a closed rim of an extruded elliptic wall at a height the wall spans lies on it over
/// all of its range, proved on the profile's own basis (`nurbs_hits::extruded::on_profile`,
/// `scx_curve::proximity::shared_basis_gap`): not the sampled stretches of the pin's
/// coincidence drop (the flag is false), whether the rim runs the wall's way or back, at the
/// wall's bottom, between its ends, or at its top a rounding above. A rim beside the wall by
/// more than the tolerance is no overlap.
#[test]
fn a_closed_rim_of_an_extruded_wall_lies_on_it_proved() {
    let wall = ellipse_rim(0.0);
    let w: Vec<f64> = wall.weights().unwrap().to_vec();
    let points = wall
        .points()
        .iter()
        .flat_map(|&[x, y, _]| [[x, y, 0.0], [x, y, 3.2]])
        .collect();
    let weights = w.iter().flat_map(|&w| [w, w]).collect();
    let n = NurbsSurface::new(
        wall.knot_vector().clone(),
        KnotVector::new(1, vec![0.0, 0.0, 3.2, 3.2]).unwrap(),
        Net::new(9, 2, points).unwrap(),
        Some(Net::new(9, 2, weights).unwrap()),
    )
    .unwrap();
    let se = n.domain();
    let s = Surface::from(n);
    let ce = Extent1d::new(0.0, 4.0).unwrap();
    let ranged = |c: NurbsCurve<3>, ce: Extent1d| {
        scx_surface::intersect_curve_ranged(
            &Curve::Nurbs(c.into()),
            &ce,
            &s,
            &se,
            zone(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    // reversed, a rim runs over [-4, 0]
    let back = Extent1d::new(-4.0, 0.0).unwrap();
    for (z, rev) in [(0.0, false), (0.0, true), (1.6, true), (3.2 + 1e-9, false)] {
        let (rim, over) = if rev {
            (ellipse_rim(z).reversed(), back)
        } else {
            (ellipse_rim(z), ce)
        };
        match ranged(rim, over) {
            Ok((h, false)) if h == [CurveSurfaceHit::Overlap { t: over }] => {}
            other => panic!("{z} {rev}: {other:?}"),
        }
    }
    // A copy whose points are a rounding apart from the wall's, as a ring's rim beside a
    // plate's is.
    let mut nudged = ellipse_rim(1.6);
    let moved: Vec<[f64; 3]> = nudged
        .points()
        .iter()
        .map(|&[x, y, z]| [x.next_up(), y, z])
        .collect();
    nudged = NurbsCurve::new(
        nudged.knot_vector().clone(),
        moved,
        nudged.weights().map(<[f64]>::to_vec),
    )
    .unwrap();
    assert!(
        matches!(ranged(nudged, ce), Ok((h, false)) if h == [CurveSurfaceHit::Overlap { t: ce }])
    );
    // An ellipse 1e-3 outside the wall's at its ends meets nothing.
    let mut wider = ellipse_rim(1.6);
    let moved: Vec<[f64; 3]> = wider
        .points()
        .iter()
        .map(|&[x, y, z]| [x * (1.0 + 1e-4), y * (1.0 + 1e-4), z])
        .collect();
    wider = NurbsCurve::new(
        wider.knot_vector().clone(),
        moved,
        wider.weights().map(<[f64]>::to_vec),
    )
    .unwrap();
    assert!(matches!(ranged(wider, ce), Ok((h, _)) if h.is_empty()));
}

/// SD36: a closed elliptic rim 1.6 outside an extruded elliptic wall (rig booleans 6848's plate
/// rim beside the ring's outer wall), below, beside and above the wall's height, is clear of it,
/// proved in the wall's cross-section before any search (`nurbs_hits::extruded::clear_of`):
/// within a budget of the readings' few units, where the search took thousands of pieces. A
/// circle that crosses the wall's ellipse still meets it, at the four crossings the closed form
/// gives (`x^2/a^2 + y^2/b^2 = 1` with `x^2 + y^2 = r^2`).
#[test]
fn a_rim_beside_an_extruded_wall_is_clear_of_it() {
    let wall = ellipse_rim(0.0);
    let w: Vec<f64> = wall.weights().unwrap().to_vec();
    let points = wall
        .points()
        .iter()
        .flat_map(|&[x, y, _]| [[x, y, 0.0], [x, y, 3.2]])
        .collect();
    let weights = w.iter().flat_map(|&w| [w, w]).collect();
    let n = NurbsSurface::new(
        wall.knot_vector().clone(),
        KnotVector::new(1, vec![0.0, 0.0, 3.2, 3.2]).unwrap(),
        Net::new(9, 2, points).unwrap(),
        Some(Net::new(9, 2, weights).unwrap()),
    )
    .unwrap();
    let se = n.domain();
    let s = Surface::from(n);
    let ce = Extent1d::new(0.0, 4.0).unwrap();
    // a control point's side of each axis, 0 on it
    let sign = |x: f64| if x == 0.0 { 0.0 } else { x.signum() };
    let grown = |z: f64, by: f64| {
        let r = ellipse_rim(z);
        let moved: Vec<[f64; 3]> = r
            .points()
            .iter()
            .map(|&[x, y, z]| [x + by * sign(x), y + by * sign(y), z])
            .collect();
        NurbsCurve::new(
            r.knot_vector().clone(),
            moved,
            r.weights().map(<[f64]>::to_vec),
        )
        .unwrap()
    };
    for z in [-1.0, 0.0, 1.6, 3.2, 5.0] {
        for by in [1.6, -1.6] {
            let got = scx_surface::intersect_curve_ranged(
                &Curve::Nurbs(grown(z, by).into()),
                &ce,
                &s,
                &se,
                zone(),
                &mut Budget::new(64),
                &Stop::new(),
            );
            assert!(
                matches!(&got, Ok((h, false)) if h.is_empty()),
                "{z} {by}: {got:?}"
            );
        }
    }
    // a NURBS circle of radius 20 about the axis at height 1.6 (the rim's nine points with
    // both semi-axes 20) crosses the ellipse four times
    let r = 20.0;
    let (a, b) = (28.4_f64, 15.2_f64);
    let x = a * ((r * r - b * b) / (a * a - b * b)).sqrt();
    let rim = ellipse_rim(1.6);
    let circle = NurbsCurve::new(
        rim.knot_vector().clone(),
        rim.points()
            .iter()
            .map(|&[px, py, pz]| [r * sign(px), r * sign(py), pz])
            .collect(),
        rim.weights().map(<[f64]>::to_vec),
    )
    .unwrap();
    let got = scx_surface::intersect_curve_ranged(
        &Curve::Nurbs(circle.into()),
        &ce,
        &s,
        &se,
        zone(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let xs: Vec<f64> = got
        .0
        .iter()
        .map(|h| match h {
            CurveSurfaceHit::Point { point, .. } => point.x.abs(),
            other => panic!("{other:?}"),
        })
        .collect();
    assert_eq!(xs.len(), 4, "{got:?}");
    assert!(xs.iter().all(|&px| (px - x).abs() < 1e-6), "{xs:?} vs {x}");
}

/// `PF1575`: the cubic wall of `scx-blend`'s traced-wall plate (profile (10, 0.8) -> cubic ->
/// (0, 6), extruded along z), continued past its face as the round's trace continues it, with
/// the face's uv box reaching v = 3 + 5.3e-14: past the net's knot at 3 by more than the
/// parameter's 64-unit cutoff (4.3e-14), but across that sliver the wall moves 5.3e-14 mm among
/// points of size 10. The plate's top edge at x = 10, z = 3 meets the wall once, at its end
/// (10, 0.8, 3), the corner of the patch, and the sliver is merged as the rounding of a point it
/// is (`merge_slivers`): one crossing, not `Undecided` at the sliver's floor.
#[test]
fn a_line_to_a_corner_beside_a_sliver_past_a_knot_meets_it_once() {
    let u = KnotVector::new(
        3,
        [-6.020_215_047_547_654; 4]
            .into_iter()
            .chain([0.0; 3])
            .chain([1.0; 3])
            .chain([7.020_215_047_547_654; 4])
            .collect(),
    )
    .unwrap();
    let v = KnotVector::new(
        1,
        vec![
            -9.040_430_095_095_31,
            -9.040_430_095_095_31,
            0.0,
            3.0,
            12.040_430_095_095_308,
            12.040_430_095_095_308,
        ],
    )
    .unwrap();
    let profile = [
        [-480.928_210_353_510_74, 877.173_993_249_146_4],
        [9.878_301_066_566_678, 3.305_445_165_765_675_6],
        [28.060_645_142_642_96, -12.444_473_104_604_839],
        [10.0, 0.8],
        [7.0, 3.0],
        [3.0, 6.0],
        [0.0, 6.0],
        [-18.060_645_142_642_96, 6.0],
        [0.121_698_933_433_307_84, -102.728_967_656_157_6],
        [490.928_210_353_510_56, -1_149.311_141_406_507_7],
    ];
    let zs = [-9.040_430_095_095_31, 0.0, 3.0, 12.040_430_095_095_306];
    let net = profile
        .iter()
        .flat_map(|&[x, y]| zs.map(|z| [x, y, z]))
        .collect();
    let n = NurbsSurface::new(u, v, Net::new(10, 4, net).unwrap(), None).unwrap();
    let s = Surface::from(n);
    let se = Extent2d::from_bounds(
        -1.665_334_536_937_735_3e-16,
        -1.0,
        0.088_586_623_235_450_3,
        3.000_000_000_000_053_3,
    )
    .unwrap();
    let got = hits(
        &line([10.0, 0.0, 3.0], [0.0, 0.8, 0.0]),
        &Extent1d::new(0.0, 1.0).unwrap(),
        &s,
        &se,
    )
    .unwrap();
    match points(&got).as_slice() {
        [(t, p, Contact::Crossing)] => {
            assert!((t - 1.0).abs() < 1e-9, "{t}");
            assert!((*p - Point3::new(10.0, 0.8, 3.0)).length() < 1e-9, "{p:?}");
        }
        other => panic!("{other:?}"),
    }
}

/// Degree 1 across u, degree 2 along v over two spans (knot 1, doubled): the side `u = 0` is
/// straight over the first span, `(0, 0, 0) (1, 0, 0) (2, 0, 0)` weights 1, 3, 1, and turns
/// a corner there, on to `(2, 2, 0)`; the side `u = 1` is bent, at `z = 1` (`PF1856`: a loft
/// wall from an arc to a straight edge, its straight side of degree 2).
fn cornered_wall() -> NurbsSurface<3> {
    let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
    let points = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.0, 1.0, 0.0],
        [2.0, 2.0, 0.0],
        [0.0, -1.0, 1.0],
        [1.0, -0.5, 1.0],
        [2.0, -1.0, 1.0],
        [3.0, 1.0, 1.0],
        [3.0, 2.0, 1.0],
    ];
    let w = vec![1.0, 3.0, 1.0, 3.0, 1.0, 1.0, 3.0, 1.0, 3.0, 1.0];
    NurbsSurface::new(
        u,
        v,
        Net::new(2, 5, points).unwrap(),
        Some(Net::new(2, 5, w).unwrap()),
    )
    .unwrap()
}

/// A line along the straight span of a side of degree 2 and on past both its ends overlaps
/// the side between them, the rest searched: past the corner it leaves the wall (`PF1856`,
/// the pin's #25935). With the extent cut to `v` in `[0.5, 1.5]` the overlap starts at the
/// side's point at `v = 0.5`, `(1, 0, 0)` (weights 1, 3, 1 at a half: `(3 + 1) / 4`).
#[test]
fn a_line_along_a_straight_side_of_degree_two_and_past_it_overlaps_it_there() {
    let s = Surface::from(cornered_wall());
    let c = line([-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let ce = Extent1d::new(0.0, 4.0).unwrap();
    for (v0, v1, from) in [(0.0, 2.0, 1.0), (0.5, 1.5, 2.0)] {
        let se = Extent2d::from_bounds(0.0, v0, 1.0, v1).unwrap();
        let got = hits(&c, &ce, &s, &se).unwrap();
        let [CurveSurfaceHit::Overlap { t }] = got.as_slice() else {
            panic!("{got:?} over v {v0}..{v1}");
        };
        // The side's ends, to the tolerance: the search beside them finds the line within
        // `tol` of the side's corner points (to its rounding), and that stretch joins the
        // overlap.
        assert!((t.min() - from).abs() <= 2.0 * TOL, "{t:?}");
        assert!((t.max() - 3.0).abs() <= 2.0 * TOL, "{t:?}");
    }
}

/// A line along a patch's straight side and on past its corner, tangent to the patch there and
/// at a sharp angle to the side it leaves by (sine 0.447), as the crease a ball's pipe runs
/// along goes on past the pipe (`PF6357`): one overlap, over the side. The whole patch lies
/// behind the plane through that corner with normal `(1, 2, 0)`, which the line crosses there.
#[test]
fn a_line_past_the_sharp_corner_of_a_patch_it_runs_along_overlaps_the_side_alone() {
    let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let points = (0..4_u8)
        .flat_map(|k| {
            let k = f64::from(k);
            [
                [1.7 * k + 0.8, -1.5, 0.1 * k * (3.0 - k) - 1.5],
                [1.5 * k + 0.5, -1.0, 0.0],
                [k, 0.0, 0.0],
            ]
        })
        .collect();
    let w = [1.0, 0.8, 1.0].repeat(4);
    let net = NurbsSurface::new(
        u,
        v,
        Net::new(4, 3, points).unwrap(),
        Some(Net::new(4, 3, w).unwrap()),
    )
    .unwrap();
    let s = Surface::from(net);
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let ce = Extent1d::new(0.0, 9.0).unwrap();
    for (o, d, over) in [
        ([-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 4.0]),
        ([8.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [5.0, 8.0]),
    ] {
        let got = hits(&line(o, d), &ce, &s, &se).unwrap();
        let [CurveSurfaceHit::Overlap { t }] = got.as_slice() else {
            panic!("{got:?} from {o:?}");
        };
        let [lo, hi] = over;
        assert!((t.min() - lo).abs() <= 2.0 * TOL, "{t:?}");
        assert!((t.max() - hi).abs() <= 2.0 * TOL, "{t:?}");
        // the proofs that spare the search charge for what they read: a unit less is too little
        let run = |budget: &mut Budget| {
            intersect_curve(&line(o, d), &ce, &s, &se, zone(), budget, &Stop::new())
        };
        let mut free = Budget::unlimited();
        run(&mut free).unwrap();
        assert_eq!(run(&mut Budget::new(free.used())).unwrap(), got);
        let short = run(&mut Budget::new(free.used() - 1)).unwrap_err();
        assert!(matches!(short, SurfaceError::Exhausted(_)), "{short:?}");
    }
}

/// Past the corner of a patch it runs along, a line may meet the patch again before it is proved
/// clear of it: here 12 tolerances on, where it crosses the sheet's fold, inside the 32 the bound
/// leaves open (every control point is less than a tolerance ahead of the plane through the
/// corner, the line at a sine of `1 / sqrt(257)` to it). The crossing is found, or the call says
/// it is undecided; it is never passed over.
#[test]
fn a_line_that_crosses_the_patch_just_past_the_corner_it_ran_along_to_is_not_called_clear() {
    // in tolerances: the second column is the first moved back along the line, and down
    let first = [
        [0.0, 0.0, 0.0],
        [4.0, -0.25, 0.0],
        [12.0, 0.125, 5.0],
        [13.0, 0.125, 0.0],
        [14.0, 0.125, -5.0],
    ];
    let back = |k: usize| {
        if k < 2 {
            [2.0, 0.0, 0.0]
        } else {
            [2.0, 0.25, 0.0]
        }
    };
    let second: [[f64; 3]; 5] = core::array::from_fn(|k| {
        let (p, b) = (first[k], back(k));
        core::array::from_fn(|i| p[i] - b[i])
    });
    let points = [first, second]
        .concat()
        .iter()
        .map(|p| p.map(|x| x * TOL))
        .collect();
    let net = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap(),
        Net::new(2, 5, points).unwrap(),
        None,
    )
    .unwrap();
    let s = Surface::from(net);
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 2.0).unwrap();
    // the crossing, half way across the sheet and along its second span
    let at = s.point(Point2::new(0.5, 1.5));
    assert!((at - Point3::new(12.0 * TOL, 0.0, 0.0)).length() < 1e-9 * TOL);
    let ce = Extent1d::new(0.0, 23.0 * TOL).unwrap();
    for (o, d) in [(-3.0, 1.0), (20.0, -1.0)] {
        match hits(&line([o * TOL, 0.0, 0.0], [d, 0.0, 0.0]), &ce, &s, &se) {
            Err(SurfaceError::Undecided { .. }) => {}
            Ok(got) => {
                let t = (12.0 - o) * d * TOL;
                assert!(
                    got.iter().any(|h| match h {
                        CurveSurfaceHit::Point { t: at, .. } => (at - t).abs() <= TOL,
                        CurveSurfaceHit::Overlap { t: over } =>
                            over.min() - TOL <= t && t <= over.max() + TOL,
                    }),
                    "{got:?} from {o}"
                );
            }
            Err(e) => panic!("{e:?} from {o}"),
        }
    }
}

/// Past the corner a line may leave the patch by its tolerance and come back within it: here off it
/// at 12 tolerances and 0.997 of one from it at 20, by a side that turns on the way, the patch's
/// rates along it all but against the line. The second contact is found, or the call says it is
/// undecided; it is never passed over (`PF6357`).
#[test]
fn a_line_that_comes_back_within_the_tolerance_past_the_corner_is_not_called_clear() {
    let ends = [
        [0.0, 0.0, 0.0],
        [5.0, -0.25, 0.0],
        [10.0, -2.0, 2.0],
        [20.0, -0.997, 0.0],
        [21.0, -2.0, -2.0],
    ];
    let points = ends
        .map(|[x, y, z]| [x - 100.0, y - 0.05, z])
        .into_iter()
        .chain(ends)
        .map(|p| p.map(|x| x * TOL))
        .collect();
    let net = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap(),
        Net::new(2, 5, points).unwrap(),
        None,
    )
    .unwrap();
    let s = Surface::from(net);
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 4.0).unwrap();
    let ce = Extent1d::new(0.0, 48.0 * TOL).unwrap();
    for (o, d) in [(-3.0, 1.0), (45.0, -1.0)] {
        match hits(&line([o * TOL, 0.0, 0.0], [d, 0.0, 0.0]), &ce, &s, &se) {
            Err(SurfaceError::Undecided { .. }) => {}
            Ok(got) => {
                let t = (20.0 - o) * d * TOL;
                assert!(
                    got.iter().any(|h| match h {
                        CurveSurfaceHit::Point { t: at, .. } => (at - t).abs() <= TOL,
                        CurveSurfaceHit::Overlap { t: over } =>
                            over.min() - TOL <= t && t <= over.max() + TOL,
                    }),
                    "{got:?} from {o}"
                );
            }
            Err(e) => panic!("{e:?} from {o}"),
        }
    }
}

/// A line a hundred tolerances off the straight side, or across it at a slant, is not read
/// as lying on it.
#[test]
fn a_line_beside_a_straight_side_of_degree_two_is_no_overlap() {
    let s = Surface::from(cornered_wall());
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 2.0).unwrap();
    let ce = Extent1d::new(0.0, 4.0).unwrap();
    let overlaps = |c: &Curve| {
        hits(c, &ce, &s, &se).is_ok_and(|h| {
            h.iter()
                .any(|h| matches!(h, CurveSurfaceHit::Overlap { .. }))
        })
    };
    assert!(!overlaps(&line([-1.0, 0.0, -100.0 * TOL], [1.0, 0.0, 0.0])));
    assert!(!overlaps(&line([-1.0, -1e-3, 0.0], [1.0, 1e-3, 0.0])));
}

/// A quarter cone of degree 3 along `u` and a rational quadratic arc across, placed by the
/// rotation `r` (rows) and offset `o`: its side `u = 0` is a pole at `(0, 0, 0.2)`, its side
/// `v = 1` the straight segment from there to `(0.03, 0, 0.2)` along `x`, and its side
/// `u = 1` the quarter circle of radius 0.2 about `(0.03, 0, 0)` (PF5192: the steep pipe of a
/// round's pinned ride, closing to a pole on the crease line it runs along).
fn cone_patch(r: [[f64; 3]; 3], o: [f64; 3]) -> NurbsSurface<3> {
    let place = |p: [f64; 3]| -> [f64; 3] {
        core::array::from_fn(|i| o[i] + r[i][0] * p[0] + r[i][1] * p[1] + r[i][2] * p[2])
    };
    let (len, rad) = (0.03, 0.2);
    let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut points = Vec::new();
    let mut w = Vec::new();
    for i in 0..4 {
        let x = len * i as f64 / 3.0;
        let rr = rad * i as f64 / 3.0;
        for (p, wt) in [
            ([x, rr, rad - rr], 1.0),
            ([x, rr, rad], core::f64::consts::FRAC_1_SQRT_2),
            ([x, 0.0, rad], 1.0),
        ] {
            points.push(place(p));
            w.push(wt);
        }
    }
    NurbsSurface::new(
        u,
        v,
        Net::new(4, 3, points).unwrap(),
        Some(Net::new(4, 3, w).unwrap()),
    )
    .unwrap()
}

/// The rotation by `angle` about the unit `axis`, as rows.
fn turned(axis: [f64; 3], angle: f64) -> [[f64; 3]; 3] {
    let n = (axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]).sqrt();
    let [x, y, z] = axis.map(|a| a / n);
    let (s, c) = fmath::sin_cos(angle);
    let k = 1.0 - c;
    [
        [c + x * x * k, x * y * k - z * s, x * z * k + y * s],
        [y * x * k + z * s, c + y * y * k, y * z * k - x * s],
        [z * x * k - y * s, z * y * k + x * s, c + z * z * k],
    ]
}

/// PF5192: a line along the straight side of a patch from its pole overlaps the side, in the
/// world frame and turned. Over exactly the side (`t` in `[1, 1.03]`) it is one overlap over
/// all of it: the line's end in the rounding of the side's end is no sliver left to the search
/// (which left it `Undecided` at the pole). From before the pole it is one overlap from the
/// pole on: the pole's touch, a rounding short of the overlap, is not a second hit (a
/// `Crossing` there in a turned frame).
#[test]
fn a_line_along_the_straight_side_of_a_patch_from_its_pole_overlaps_it() {
    let frames = [
        (
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            [0.0; 3],
        ),
        (turned([0.3, -0.7, 0.5], 0.9), [1.3, -0.4, 2.1]),
        (turned([1.0, 2.0, 3.0], 0.37), [0.0; 3]),
    ];
    for (r, o) in frames {
        let s = Surface::from(cone_patch(r, o));
        let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        // the line `x` from `-1` along the side, its point at `t = 1` the pole
        let at =
            |x: f64| -> [f64; 3] { core::array::from_fn(|i| o[i] + r[i][0] * x + r[i][2] * 0.2) };
        let (p0, p1) = (at(-1.0), at(0.0));
        let c = line(p0, core::array::from_fn(|i| p1[i] - p0[i]));
        for (lo, hi) in [(1.0, 1.03), (0.5, 1.03), (0.0, 3.0)] {
            let ce = Extent1d::new(lo, hi).unwrap();
            let got = hits(&c, &ce, &s, &se).unwrap();
            let [CurveSurfaceHit::Overlap { t }] = got.as_slice() else {
                panic!("{got:?} over {lo}..{hi} in {r:?}");
            };
            assert!((t.min() - lo.max(1.0)).abs() <= 2.0 * TOL, "{t:?}");
            assert!((t.max() - 1.03).abs() <= 2.0 * TOL, "{t:?}");
        }
    }
}

/// A fan of quarter circles of radius `rho` through the origin, each tangent there to the
/// `x` axis, turned about it by `0..beta` (rational quadratic both ways): its `v = 1` side is
/// a pole at the origin, and every section leaves the pole along `x` (a round's pipe pinned
/// to a pole on the crease line it rides, PF5151).
fn pole_fan(rho: f64, beta: f64, r: [[f64; 3]; 3], o: [f64; 3]) -> NurbsSurface<3> {
    let place = |p: [f64; 3]| -> [f64; 3] {
        core::array::from_fn(|i| o[i] + r[i][0] * p[0] + r[i][1] * p[1] + r[i][2] * p[2])
    };
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let section = [([rho, rho], 1.0), ([rho, 0.0], half), ([0.0, 0.0], 1.0)];
    let (sb, cb) = fmath::sin_cos(beta);
    let (sh, ch) = fmath::sin_cos(beta / 2.0);
    let mut points = Vec::new();
    let mut w = Vec::new();
    for (c, s, wu) in [(1.0, 0.0, 1.0), (1.0, sh / ch, ch), (cb, sb, 1.0)] {
        for ([x, y], wv) in section {
            points.push(place([x, y * c, y * s]));
            w.push(wu * wv);
        }
    }
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(
        k.clone(),
        k,
        Net::new(3, 3, points).unwrap(),
        Some(Net::new(3, 3, w).unwrap()),
    )
    .unwrap()
}

/// PF5192: the `x` axis touches the pole fan at its pole, once, in the world frame and
/// turned, over a range through the pole and from it. The feet of the line's points just past
/// the pole sit where the sheet's `u` partial vanishes, so no foot is provable there and the
/// search was `Undecided` at the pole (the PF5151 pinned pipe against its crease line).
#[test]
fn a_line_along_the_tangent_at_a_pole_of_every_section_touches_it_once() {
    let frames = [
        (
            [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            [0.0; 3],
        ),
        (turned([0.3, -0.7, 0.5], 0.9), [1.3, -0.4, 2.1]),
    ];
    for (r, o) in frames {
        for (rho, beta) in [(0.02, 0.5), (0.018, 0.01)] {
            let s = Surface::from(pole_fan(rho, beta, r, o));
            let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
            // the line `x` from `-1`, the pole at `t = 1`
            let p0: [f64; 3] = core::array::from_fn(|i| o[i] - r[i][0]);
            let c = line(p0, [r[0][0], r[1][0], r[2][0]]);
            for (lo, hi) in [(0.0, 2.0), (0.5, 1.0 + rho), (1.0, 1.5)] {
                let ce = Extent1d::new(lo, hi).unwrap();
                let got = points(&hits(&c, &ce, &s, &se).unwrap());
                let [(t, _, Contact::Tangent)] = got.as_slice() else {
                    panic!("{got:?} over {lo}..{hi}, rho {rho}, in {r:?}");
                };
                assert!((t - 1.0).abs() <= TOL, "{t}");
            }
        }
    }
}

/// A band over six rational arcs (weights `1`, `0.99`) climbing a helix's pitch, with a
/// height along `z`: the side face of a cut thread (PF1936, the 024 taper thread's front
/// view). Its points are `C(u) + v h z`, so where a line along `-y` crosses it is
/// `C_x(u) = x0` alone.
fn thread_band() -> NurbsSurface<3> {
    let pts: Vec<[f64; 3]> = vec![
        [
            -2.0103007287747014e-13,
            10.518571428571438,
            14.362975084634375,
        ],
        [
            -2.0103007287747014e-13,
            10.518571428571438,
            14.665596343937063,
        ],
        [-1.5286304706632212, 10.51987351190474, 14.40464175130104],
        [-1.5286304706632212, 10.51987351190474, 14.707263010603732],
        [-2.994413345194331, 10.086060907210305, 14.44630841796771],
        [-2.994413345194331, 10.086060907210305, 14.748929677270398],
        [-4.46055897863464, 9.652140604364062, 14.487975084634373],
        [-4.46055897863464, 9.652140604364062, 14.790596343937063],
        [-5.742573264018445, 8.81888840979729, 14.529641751301043],
        [-5.742573264018445, 8.81888840979729, 14.83226301060373],
        [-7.0249046542390765, 7.985429726875829, 14.571308417967709],
        [-7.0249046542390765, 7.985429726875829, 14.873929677270398],
        [-8.016994616781746, 6.821477547143255, 14.612975084634371],
        [-8.016994616781746, 6.821477547143255, 14.91559634393706],
        [-9.009329801656328, 5.65723716795518, 14.654641751301037],
        [-9.009329801656328, 5.65723716795518, 14.957263010603727],
        [-9.629273469311714, 4.258718441371209, 14.696308417967707],
        [-9.629273469311714, 4.258718441371209, 14.998929677270395],
        [-10.249370193920184, 2.8598536418364366, 14.73797508463437],
        [-10.249370193920184, 2.8598536418364366, 15.04059634393706],
        [-10.445693683649635, 1.3423557793575278, 14.779641751301039],
        [-10.445693683649635, 1.3423557793575278, 15.082263010603727],
        [
            -10.642065405279041,
            -0.17551740511904737,
            14.821308417967701,
        ],
        [
            -10.642065405279041,
            -0.17551740511904737,
            15.123929677270391,
        ],
        [-10.39831673367035, -1.686506300610336, 14.862975084634371],
        [-10.39831673367035, -1.686506300610336, 15.16559634393706],
    ];
    let ws: Vec<f64> = vec![
        1.0,
        1.0,
        0.9896069698863664,
        0.9896069698863664,
        1.0,
        1.0,
        0.9896069698863664,
        0.9896069698863664,
        1.0,
        1.0,
        0.9896069698863664,
        0.9896069698863664,
        1.0,
        1.0,
        0.9896069698863664,
        0.9896069698863664,
        1.0,
        1.0,
        0.9896069698863664,
        0.9896069698863664,
        1.0,
        1.0,
        0.9896069698863664,
        0.9896069698863664,
        1.0,
        1.0,
    ];
    let knots = vec![
        56.5486677646163,
        56.5486677646163,
        56.5486677646163,
        56.83726551494607,
        56.83726551494607,
        57.12586326527583,
        57.12586326527583,
        57.414461015605596,
        57.414461015605596,
        57.70305876593537,
        57.70305876593537,
        57.99165651626514,
        57.99165651626514,
        58.2802542665949,
        58.2802542665949,
        58.2802542665949,
    ];
    NurbsSurface::new(
        KnotVector::new(2, knots).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(13, 2, pts).unwrap(),
        Some(Net::new(13, 2, ws).unwrap()),
    )
    .unwrap()
}

#[test]
fn a_line_whose_feet_run_to_the_side_of_their_box_crosses_a_thread_band() {
    // PF1936: past the crossing the line's feet run off the band's end, to the side of
    // the box they were proved in; Krawczyk's image there stuck out of that box by
    // `1.3e-5` at every `t`, and cutting `t` to its rounding halted Undecided.
    let s = Surface::from(thread_band());
    let se =
        Extent2d::from_bounds(56.5486677646163, 0.0, 58.2802542665949, 0.9999999999999912).unwrap();
    let o = [-10.498985557659994, 0.8336268057277146, 15.096233360494383];
    let at = |u: f64, v: f64| s.point(Point2::new(u, v));
    // truth: `C_x(u) = x0` by bisection where `C_x` rises through `x0`, then `y` and `v`
    let (mut lo, mut hi) = (58.1, 58.28);
    assert!(at(lo, 0.0).x < o[0] && at(hi, 0.0).x > o[0]);
    for _ in 0..200 {
        let m = 0.5 * (lo + hi);
        if at(m, 0.0).x < o[0] {
            lo = m;
        } else {
            hi = m;
        }
    }
    let base = at(lo, 0.0);
    let h = at(lo, 1.0).z - base.z;
    let (t_true, v_true) = (o[1] - base.y, (o[2] - base.z) / h);
    assert!(t_true > 1.0 && (0.0..1.0).contains(&v_true));
    for far in [3.0, 30.0] {
        let ce = Extent1d::new(0.0, far).unwrap();
        let got = intersect_curve(
            &line(o, [0.0, -1.0, 0.0]),
            &ce,
            &s,
            &se,
            Resolution::DEFAULT,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let got = points(&got);
        // the line starts on the band's top rim, then crosses it once
        assert_eq!(got.len(), 2, "{far}: {got:?}");
        assert!(got[0].0.abs() <= 1e-9, "{got:?}");
        let (t, p, contact) = got[1];
        assert_eq!(contact, Contact::Crossing, "{far}");
        assert!((t - t_true).abs() <= 1e-6, "{far}: {t} vs {t_true}");
        assert!((p - at(lo, v_true)).length() <= 1e-6, "{p:?}");
    }
}

/// Row `PF2009`: `scx-blend`'s cubic strip lb56 (w 1.2, h 1.2, its outer top edge rounded r
/// 1.2): the round's rail, the outer cubic offset by 1.2 (a cubic of 136 points, its knots
/// every 1/32 and continued to `[-0.218, 1.218]`), at z = 1.2, against the strip's inner wall
/// (the inner cubic `(8.8, 0) (8.8, 4.84) (4.84, 8.8) (0, 8.8)` swept along z from 0 to 1.2).
/// The rail lies level with the wall's top edge, touches it tangentially at the wall's ends
/// (t = 0 and 1, where `w == r`) and crosses it at about 7e-5 rad near t = 0.102 and 0.898;
/// its plan distance to the profile (a direct foot search in the plan) is within 1e-5 over
/// t in about [0, 0.036], [0.089, 0.112], [0.888, 0.911] and [0.964, 1], and up to 1.45e-3
/// between. Each meeting lies in its stretch, and the search decides: before the row, every
/// piece's foot box stayed as wide as the patch (Krawczyk contracts slowly over it, and the
/// box about Newton's foot was wider than the box across the top side, which is the
/// rounding's), so the stretch at t = 0 was cut to the floor until it ended `Undecided` at
/// t = 1/64.
#[test]
fn a_rail_level_with_a_walls_top_edge_is_decided() {
    let mut net = Vec::new();
    for [x, y] in [[0.0, 8.8], [4.84, 8.8], [8.8, 4.84], [8.8, 0.0]] {
        for z in [0.0, 1.2] {
            net.push([x, y, z]);
        }
    }
    let n = NurbsSurface::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.2, 1.2]).unwrap(),
        Net::new(4, 2, net).unwrap(),
        None,
    )
    .unwrap();
    let se = n.domain();
    let s = Surface::from(n);
    let knots = vec![
        -0.21818181818181823,
        -0.21818181818181823,
        -0.21818181818181823,
        -0.21818181818181823,
        -0.19090909090909094,
        -0.19090909090909094,
        -0.19090909090909094,
        -0.16363636363636366,
        -0.16363636363636366,
        -0.16363636363636366,
        -0.13636363636363638,
        -0.13636363636363638,
        -0.13636363636363638,
        -0.10909090909090911,
        -0.10909090909090911,
        -0.10909090909090911,
        -0.08181818181818185,
        -0.08181818181818185,
        -0.08181818181818185,
        -0.054545454545454564,
        -0.054545454545454564,
        -0.054545454545454564,
        -0.027272727272727282,
        -0.027272727272727282,
        -0.027272727272727282,
        0.0,
        0.0,
        0.0,
        0.03125,
        0.03125,
        0.03125,
        0.0625,
        0.0625,
        0.0625,
        0.09375,
        0.09375,
        0.09375,
        0.125,
        0.125,
        0.125,
        0.15625,
        0.15625,
        0.15625,
        0.1875,
        0.1875,
        0.1875,
        0.21875,
        0.21875,
        0.21875,
        0.25,
        0.25,
        0.25,
        0.28125,
        0.28125,
        0.28125,
        0.3125,
        0.3125,
        0.3125,
        0.34375,
        0.34375,
        0.34375,
        0.375,
        0.375,
        0.375,
        0.40625,
        0.40625,
        0.40625,
        0.4375,
        0.4375,
        0.4375,
        0.46875,
        0.46875,
        0.46875,
        0.5,
        0.5,
        0.5,
        0.53125,
        0.53125,
        0.53125,
        0.5625,
        0.5625,
        0.5625,
        0.59375,
        0.59375,
        0.59375,
        0.625,
        0.625,
        0.625,
        0.65625,
        0.65625,
        0.65625,
        0.6875,
        0.6875,
        0.6875,
        0.71875,
        0.71875,
        0.71875,
        0.75,
        0.75,
        0.75,
        0.78125,
        0.78125,
        0.78125,
        0.8125,
        0.8125,
        0.8125,
        0.84375,
        0.84375,
        0.84375,
        0.875,
        0.875,
        0.875,
        0.90625,
        0.90625,
        0.90625,
        0.9375,
        0.9375,
        0.9375,
        0.96875,
        0.96875,
        0.96875,
        1.0,
        1.0,
        1.0,
        1.0545454545454547,
        1.0545454545454547,
        1.0545454545454547,
        1.1090909090909091,
        1.1090909090909091,
        1.1090909090909091,
        1.1636363636363636,
        1.1636363636363636,
        1.1636363636363636,
        1.190909090909091,
        1.190909090909091,
        1.190909090909091,
        1.2181818181818183,
        1.2181818181818183,
        1.2181818181818183,
        1.2181818181818183,
    ];
    let rail = vec![
        [8.195280249601261, -3.290830360416132, 1.2],
        [8.24741153832245, -3.1496333635670846, 1.2],
        [8.295943011762738, -3.0088298858037796, 1.2],
        [8.340966335874189, -2.8684660164485103, 1.2],
        [8.38598965998564, -2.728102147093241, 1.2],
        [8.427504857029335, -2.5881778573878416, 1.2],
        [8.465601017393263, -2.448737147173223, 1.2],
        [8.503697177757191, -2.309296436958604, 1.2],
        [8.538374318245046, -2.1703392736344953, 1.2],
        [8.569718659796113, -2.0319080289745033, 1.2],
        [8.60106300134718, -1.8934767843145115, 1.2],
        [8.629074554540148, -1.7555714232558524, 1.2],
        [8.65383646492382, -1.6182331984001561, 1.2],
        [8.678598375307493, -1.4808949735444599, 1.2],
        [8.700110646829817, -1.3441238488958929, 1.2],
        [8.718453240494341, -1.2079604923368068, 1.2],
        [8.736795834158865, -1.0717971357777205, 1.2],
        [8.75196874726665, -0.9362415119439472, 1.2],
        [8.764048747081153, -0.8013342406887958, 1.2],
        [8.776128746895656, -0.6664269694336443, 1.2],
        [8.785115824435097, -0.5321680175089394, 1.2],
        [8.791083641352277, -0.3985984726910863, 1.2],
        [8.797051458269456, -0.2650289278732332, 1.2],
        [8.8, -0.13214876033057854, 1.2],
        [8.8, -2.5543653979684156e-39, 1.2],
        [8.8, 0.15142045454545452, 1.2],
        [8.796128818922252, 0.30188070744090856, 1.2],
        [8.788488573582917, 0.4513153126807222, 1.2],
        [8.780848328243582, 0.6007499179205359, 1.2],
        [8.769438973121547, 0.7491589138297379, 1.2],
        [8.754358646003755, 0.8964738531120875, 1.2],
        [8.739278318885964, 1.0437887923944371, 1.2],
        [8.720526969752754, 1.1900097007045987, 1.2],
        [8.698199476984659, 1.3350646492165978, 1.2],
        [8.675871984216563, 1.480119597728597, 1.2],
        [8.64996829638519, 1.6240085994641205, 1.2],
        [8.62058079618714, 1.7666559544400573, 1.2],
        [8.59119329598909, 1.9093033094159941, 1.2],
        [8.55832193335732, 2.0507090188399912, 1.2],
        [8.522057358980597, 2.1907935059610155, 1.2],
        [8.485792784603873, 2.33087799308204, 1.2],
        [8.446134952064302, 2.4696412486950643, 1.2],
        [8.403173505622135, 2.606999880827882, 1.2],
        [8.360212059179968, 2.7443585129606993, 1.2],
        [8.313946957792314, 2.8803125037625823, 1.2],
        [8.264467496632564, 3.0147748507743715, 1.2],
        [8.214988035472814, 3.1492371977861606, 1.2],
        [8.162294180031287, 3.2822078764402662, 1.2],
        [8.106475443893423, 3.4135965938109303, 1.2],
        [8.050656707755559, 3.5449853111815943, 1.2],
        [7.991713063586371, 3.674792037905809, 1.2],
        [7.929734707611971, 3.8029235968782267, 1.2],
        [7.867756351637571, 3.931055155850644, 1.2],
        [7.802743263909302, 4.057511514703233, 1.2],
        [7.734786677948721, 4.182197076770038, 1.2],
        [7.66683009198814, 4.306882638836843, 1.2],
        [7.5959299951176975, 4.429797370328241, 1.2],
        [7.522178902614024, 4.5508437526138295, 1.2],
        [7.44842781011035, 4.671890134899418, 1.2],
        [7.371825716227652, 4.791068134111848, 1.2],
        [7.29246655576636, 4.908278818261994, 1.2],
        [7.213107395305069, 5.025489502412141, 1.2],
        [7.130991168978383, 5.140732838661563, 1.2],
        [7.046213268358356, 5.253908982915135, 1.2],
        [6.9614353677383285, 5.367085127168707, 1.2],
        [6.873995799462458, 5.4781940485137195, 1.2],
        [6.783991356215596, 5.587135469658307, 1.2],
        [6.693986912968734, 5.696076890802894, 1.2],
        [6.601417606765009, 5.802850783489763, 1.2],
        [6.506381490990334, 5.907356881643118, 1.2],
        [6.411345375215658, 6.011862979796472, 1.2],
        [6.3138424667260535, 6.114101258426232, 1.2],
        [6.213971862576143, 6.213971862576143, 1.2],
        [6.114101258426232, 6.3138424667260535, 1.2],
        [6.011862979796472, 6.411345375215658, 1.2],
        [5.907356881643118, 6.506381490990334, 1.2],
        [5.802850783489763, 6.601417606765009, 1.2],
        [5.696076890802893, 6.693986912968735, 1.2],
        [5.587135469658306, 6.783991356215597, 1.2],
        [5.478194048513719, 6.873995799462459, 1.2],
        [5.367085127168707, 6.9614353677383285, 1.2],
        [5.253908982915135, 7.046213268358356, 1.2],
        [5.140732838661563, 7.130991168978383, 1.2],
        [5.025489502412141, 7.213107395305069, 1.2],
        [4.908278818261994, 7.29246655576636, 1.2],
        [4.791068134111848, 7.371825716227652, 1.2],
        [4.671890134899418, 7.448427810110349, 1.2],
        [4.5508437526138295, 7.522178902614023, 1.2],
        [4.429797370328241, 7.595929995117697, 1.2],
        [4.306882638836843, 7.666830091988138, 1.2],
        [4.182197076770038, 7.734786677948719, 1.2],
        [4.057511514703233, 7.8027432639093, 1.2],
        [3.9310551558506437, 7.867756351637571, 1.2],
        [3.8029235968782262, 7.929734707611971, 1.2],
        [3.6747920379058088, 7.991713063586371, 1.2],
        [3.544985311181595, 8.050656707755559, 1.2],
        [3.413596593810931, 8.106475443893423, 1.2],
        [3.282207876440267, 8.162294180031287, 1.2],
        [3.149237197786162, 8.214988035472816, 1.2],
        [3.014774850774373, 8.264467496632566, 1.2],
        [2.8803125037625836, 8.313946957792316, 1.2],
        [2.7443585129606998, 8.36021205917997, 1.2],
        [2.6069998808278823, 8.403173505622137, 1.2],
        [2.4696412486950647, 8.446134952064304, 1.2],
        [2.3308779930820402, 8.485792784603873, 1.2],
        [2.190793505961016, 8.522057358980597, 1.2],
        [2.0507090188399917, 8.55832193335732, 1.2],
        [1.9093033094159937, 8.591193295989088, 1.2],
        [1.7666559544400569, 8.620580796187138, 1.2],
        [1.62400859946412, 8.649968296385188, 1.2],
        [1.4801195977285972, 8.675871984216563, 1.2],
        [1.335064649216598, 8.698199476984659, 1.2],
        [1.1900097007045989, 8.720526969752754, 1.2],
        [1.043788792394437, 8.739278318885962, 1.2],
        [0.8964738531120873, 8.754358646003753, 1.2],
        [0.7491589138297376, 8.769438973121545, 1.2],
        [0.6007499179205358, 8.78084832824358, 1.2],
        [0.45131531268072217, 8.788488573582915, 1.2],
        [0.30188070744090856, 8.79612881892225, 1.2],
        [0.1514204545454547, 8.8, 1.2],
        [1.2918958832002694e-16, 8.8, 1.2],
        [-0.2642975206611576, 8.8, 1.2],
        [-0.5315196981784939, 8.78820874671016, 1.2],
        [-0.8013342406887973, 8.764048747081151, 1.2],
        [-1.0711487831990996, 8.739888747452143, 1.2],
        [-1.3435567486887638, 8.703360285691165, 1.2],
        [-1.618233198400156, 8.65383646492382, 1.2],
        [-1.892909648111548, 8.604312644156476, 1.2],
        [-2.169855726743986, 8.54179333812112, 1.2],
        [-2.4487371471732224, 8.465601017393265, 1.2],
        [-2.5881778573878416, 8.427504857029337, 1.2],
        [-2.7281021470932405, 8.38598965998564, 1.2],
        [-2.8684660164485103, 8.340966335874189, 1.2],
        [-3.00882988580378, 8.295943011762738, 1.2],
        [-3.149633363567081, 8.247411538322446, 1.2],
        [-3.290830360416129, 8.195280249601257, 1.2],
    ];
    let c = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), rail, None).unwrap();
    let zone = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let got = intersect_curve(
        &Curve::Nurbs(c.into()),
        &Extent1d::new(0.0, 1.0).unwrap(),
        &s,
        &se,
        zone,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let stretches = [(0.0, 0.036), (0.089, 0.112), (0.888, 0.911), (0.964, 1.0)];
    assert_eq!(got.len(), stretches.len(), "{got:?}");
    for (h, (lo, hi)) in got.iter().zip(stretches) {
        let (a, b) = match h {
            CurveSurfaceHit::Point { t, .. } => (*t, *t),
            CurveSurfaceHit::Overlap { t } => (t.min(), t.max()),
        };
        assert!(lo <= a && b <= hi, "{h:?} not in [{lo}, {hi}]: {got:?}");
    }
}

/// A flat bilinear patch, `x = 2u` and `y = fast * v` (or `x = fast * u` and `y = 2v` where
/// `swap`), over the extent `x <= 1` (`y <= 1`): speed 2 across that side and `fast` along it.
fn uneven(fast: f64, swap: bool) -> (Surface, Extent2d) {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let (su, sv) = if swap { (fast, 2.0) } else { (2.0, fast) };
    let pts = vec![
        [0.0, 0.0, 0.0],
        [0.0, sv, 0.0],
        [su, 0.0, 0.0],
        [su, sv, 0.0],
    ];
    let n = NurbsSurface::new(k(), k(), Net::new(2, 2, pts).unwrap(), None).unwrap();
    let se = if swap {
        Extent2d::from_bounds(0.0, 0.0, 1.0, 0.5)
    } else {
        Extent2d::from_bounds(0.0, 0.0, 0.5, 1.0)
    };
    (Surface::from(n), se.unwrap())
}

/// A quadratic B-spline curve through `pts` on uniform knots, `t` in `[0, pts.len() - 2]`.
fn quadratic(pts: Vec<[f64; 3]>) -> (Curve, Extent1d) {
    let n = pts.len();
    let mut knots = vec![0.0; 3];
    knots.extend((1..n - 2).map(|i| i as f64));
    knots.extend([(n - 2) as f64; 3]);
    let c = NurbsCurve::new(KnotVector::new(2, knots).unwrap(), pts, None).unwrap();
    (c.into(), Extent1d::new(0.0, (n - 2) as f64).unwrap())
}

/// A curve that starts 0.2 tol inside the side `x = 1` of a flat patch, steps out to `x = 1 +
/// off` at once, runs along the side in the patch's plane for `t` in `[1, 2]`, then rises as
/// `z = (t - 2)^2` (gu-review-1's probe B, row PF2739). Where `off` is half a tolerance its
/// feet lie a quarter tolerance past the side in `u`, within `tol` in space: the curve is on
/// the patch to `hypot(z, off) = tol`, however fast the patch runs along the side. With one
/// band for both directions, `tol / 10` in `u` on the patch whose `|S_v|` is 10, the run past
/// `t = 1` was dropped as past the side. Three tolerances out, it meets the patch only about its
/// start.
#[test]
fn a_curve_along_the_side_of_an_uneven_patch_overlaps_it_to_where_it_rises() {
    for (fast, swap) in [(10.0, false), (10.0, true), (2.0, false)] {
        let (s, se) = uneven(fast, swap);
        let p = |x: f64, y: f64, z: f64| if swap { [y, x, z] } else { [x, y, z] };
        let along = |off: f64| {
            let (x, y) = (1.0 + off, fast / 10.0);
            quadratic(vec![
                p(1.0 - 0.2 * TOL, y, 0.0),
                p(x, y + 1e-7, 0.0),
                p(x, y + 2e-7, 0.0),
                p(x, fast / 2.0, 0.0),
                p(x, fast / 2.0 + 1.0, 1.0),
            ])
        };
        let (c, ce) = along(0.5 * TOL);
        let got = hits(&c, &ce, &s, &se);
        let got = got.unwrap_or_else(|e| panic!("{fast} {swap}: {e:?}"));
        // The last span rises as `z = (t - 2)^2` from half a tolerance past the side, so it is
        // within `tol` of the face to `hypot(z, tol / 2) = tol`: `z = sqrt(3) / 2 tol`,
        // `t = 2 + sqrt(sqrt(3) / 2 tol)`, the distance read to a 64th of `tol`, so `z` to a 32nd (row PF2812; before, to
        // `|delta| + reach past the side <= tol`, `z <= tol / 2`).
        let [[lo, hi]] = stretches(&got)[..] else {
            panic!("{fast} {swap}: {got:?}");
        };
        let rise = |z: f64| 2.0 + (z * TOL).sqrt();
        let least = rise(0.75_f64.sqrt() - 1.0 / 32.0);
        let most = rise(0.75_f64.sqrt() + 1.0 / 32.0);
        assert!(lo.abs() <= 4.0 * TOL, "{fast} {swap}: {got:?}");
        assert!(least <= hi && hi <= most, "{fast} {swap}: {got:?}");
        let (c, ce) = along(3.0 * TOL);
        // only about its start, as a point or a short overlap
        let got = hits(&c, &ce, &s, &se).unwrap();
        let end = |h: &CurveSurfaceHit| match h {
            CurveSurfaceHit::Overlap { t } => t.max(),
            CurveSurfaceHit::Point { t, .. } => *t,
        };
        assert!(got.iter().all(|h| end(h) < 1.0), "{fast} {swap}: {got:?}");
    }
}

/// The flat rectangle `[0, 0.051] x [0, 0.01]` as a quadratic patch whose middle row across its
/// long way is at `x = 0.0005`: `x = 0.001 u + 0.05 u^2`, so past `u = 0` the patch slows down;
/// or at 0.0255, where it runs evenly. The same in `v` where `swap`.
fn slowing(even: bool, swap: bool) -> (Surface, Extent2d) {
    let xs = [0.0, if even { 0.0255 } else { 0.0005 }, 0.051];
    let ys = [0.0, 0.005, 0.01];
    let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = (0..9)
        .map(|n| (n / 3, n % 3))
        .map(|(a, b)| if swap { (b, a) } else { (a, b) })
        .map(|(i, j)| [xs[i], ys[j], 0.0])
        .collect();
    let s = NurbsSurface::new(k(), k(), Net::new(3, 3, pts).unwrap(), None).unwrap();
    (s.into(), Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap())
}

/// A line along the side `x = 0` of a flat patch, `off` tolerances past it: on the patch over
/// its whole length to one tolerance, and not at all past that, however the patch's own
/// parameter runs on past the side (row PF2812, a reviewer's pair). `x = 0.001 u + 0.05 u^2` has
/// its foot 0.98 tolerances out at `u = -0.0010334`, where the reach read from the partials
/// nearer the side was 0.0010010: the line was dropped with no proof.
#[test]
fn a_line_past_a_side_the_patch_slows_down_past_is_read_by_its_distance() {
    for (even, swap) in [(false, false), (false, true), (true, false), (true, true)] {
        let (s, se) = slowing(even, swap);
        for off in [0.5, 0.9, 0.98, 0.999, 1.001, 1.02, 1.1, 1.5, 3.0] {
            let (c, ce) = straight([-off * TOL, 0.004_999, 0.0], [-off * TOL, 0.005_001, 0.0]);
            let got = hits(&c, &ce, &s, &se);
            let got = got.unwrap_or_else(|e| panic!("{even} {swap} {off}: {e:?}"));
            if off < 1.0 {
                assert_eq!(
                    stretches(&got),
                    [[0.0, 1.0]],
                    "{even} {swap} {off}: {got:?}"
                );
            } else {
                assert!(got.is_empty(), "{even} {swap} {off}: {got:?}");
            }
        }
    }
}

/// An arc beside the rim of a quarter of a unit ball's upper half, 0.95 tolerances below the
/// rim's plane and half a tolerance off the ball: `hypot(0.95, 0.5) = 1.07` tolerances from the
/// face all along, so no hit (row PF2812: undecided, its pieces' `delta` read too wide and the
/// pieces not cut).
#[test]
fn an_arc_just_past_the_tolerance_of_a_balls_rim_is_clear_of_it() {
    let at = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let ball: Surface = Sphere::new(at(0.0), Length::from_mm(1.0), Sense::Forward)
        .unwrap()
        .into();
    let se = Extent2d::from_bounds(0.0, 0.5, 0.25, 1.0).unwrap();
    let s = Surface::from(ball.to_nurbs(&se).unwrap());
    let ce = Extent1d::new(0.2, 1.2).unwrap();
    for off in [0.5 * TOL, -0.5 * TOL] {
        let r = Length::from_mm(1.0 + off);
        let arc = |z: f64| Curve::from(Circle::new(at(z), r, Sense::Forward).unwrap());
        let got = hits(&arc(-0.95 * TOL), &ce, &s, &se);
        assert!(got.as_ref().is_ok_and(Vec::is_empty), "{off:e}: {got:?}");
    }
}

/// A line in the plane `z = 1` past the pole of an octant of the unit ball (`x`, `y`, `z >= 0`),
/// along `(1, -1, 0)` through `(-a, -a, 1)`, `a` tolerances: the octant's nearest point is its
/// corner, the pole, `sqrt(2) a` tolerances off, so no hit for `a` past `sqrt(1/2)` (row PF2812:
/// undecided at 0.9 and 0.95, `S_u` being 0 at the pole).
#[test]
fn a_line_past_the_pole_of_an_octant_is_clear_of_it() {
    let at = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let ball: Surface = Sphere::new(at, Length::from_mm(1.0), Sense::Forward)
        .unwrap()
        .into();
    let se = Extent2d::from_bounds(0.0, 0.5, 0.25, 1.0).unwrap();
    let s = Surface::from(ball.to_nurbs(&se).unwrap());
    for a in [0.75, 0.9, 0.95, 2.0] {
        let m = -a * TOL;
        let line = Line::new(Point3::new(m, m, 1.0), Vec3::new(1.0, -1.0, 0.0)).unwrap();
        let ce = Extent1d::new(-0.1, 0.1).unwrap();
        let got = hits(&line.into(), &ce, &s, &se);
        assert!(got.as_ref().is_ok_and(Vec::is_empty), "{a}: {got:?}");
    }
}

/// The distance from `p` to the flat face `0 <= x <= xm`, `0 <= y <= ym`, `z = 0`.
fn to_rect(p: Point3, xm: f64, ym: f64) -> f64 {
    let dx = (p.x - xm).max(-p.x).max(0.0);
    let dy = (p.y - ym).max(-p.y).max(0.0);
    fmath::hypot(fmath::hypot(dx, dy), p.z)
}

/// The largest distance to the face, by `to`, over the curve at each hit (an overlap read at
/// 401 points along it), in tolerances.
fn farthest(c: &Curve, got: &[CurveSurfaceHit], to: &dyn Fn(Point3) -> f64) -> f64 {
    got.iter()
        .map(|h| match h {
            CurveSurfaceHit::Overlap { t } => (0..=400)
                .map(|i| to(c.point(t.min() + (t.max() - t.min()) * f64::from(i) / 400.0)))
                .fold(0.0, f64::max),
            CurveSurfaceHit::Point { t, .. } => to(c.point(*t)),
        })
        .fold(0.0, f64::max)
        / TOL
}

/// A straight quadratic B-spline from `a` to `b` (a NURBS curve, not a line), `t` in `[0, 1]`.
fn straight(a: [f64; 3], b: [f64; 3]) -> (Curve, Extent1d) {
    let m = [
        (a[0] + b[0]) / 2.0,
        (a[1] + b[1]) / 2.0,
        (a[2] + b[2]) / 2.0,
    ];
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(k, vec![a, m, b], None).unwrap();
    (c.into(), Extent1d::new(0.0, 1.0).unwrap())
}

/// Either no hit, or undecided: never a hit farther than `tol` from the face.
fn no_far_hit(c: &Curve, ce: &Extent1d, s: &Surface, se: &Extent2d, to: &dyn Fn(Point3) -> f64) {
    match hits(c, ce, s, se) {
        Ok(got) => assert!(
            got.is_empty() || farthest(c, &got, to) <= 1.0,
            "{got:?}: {} tol",
            farthest(c, &got, to)
        ),
        Err(SurfaceError::Undecided { .. }) => {}
        Err(e) => panic!("{e:?}"),
    }
}

/// A curve along a side of a flat patch, `a` tolerances past the side in the plane and `b`
/// above it, is within `tol` of the face only where `hypot(a, b) <= 1`. A foot past the side
/// within its band in the uv is on the side (PF2008) only where `|delta|` plus the feet's
/// reach past the side, in space, is within `tol`; else such a curve, about 1.27 tol from
/// the face at `a = b = 0.9`, read as an overlap on the even patch (`|S_v|` 0.02, main) and,
/// with the band per direction, on uneven ones too (cb-review-1, row PF2739). It is no hit
/// now (a foot box not proved on the side leaves past it, as one past the band does); the
/// test also admits undecided. The curve in the plane within `tol` of the side (`b = 0`) stays an overlap
/// along it, on every patch, as a line and as a NURBS curve, and along a `v` side too.
#[test]
fn a_curve_off_the_sheet_and_past_the_side_is_no_overlap() {
    let tests = [
        // (patch across a u side: speed along it; v side)
        (0.02, false),
        (10.0, false),
        (10.0, true),
    ];
    for (fast, v_side) in tests {
        let (s, se, xm, ym) = if v_side {
            let (s, se) = flat(2.0, fast, 1.0, 0.5);
            (s, se, 2.0, fast / 2.0)
        } else {
            let (s, se) = flat(2.0, fast, 0.5, 1.0);
            (s, se, 1.0, fast)
        };
        let to = |p: Point3| to_rect(p, xm, ym);
        let along = |a: f64, b: f64| {
            if v_side {
                let y = ym + a * TOL;
                ([0.4, y, b * TOL], [1.6, y, b * TOL])
            } else {
                let x = xm + a * TOL;
                ([x, 0.2 * fast, b * TOL], [x, 0.8 * fast, b * TOL])
            }
        };
        for (a, b) in [(0.5, 0.0), (0.9, 0.0)] {
            let (p, q) = along(a, b);
            let (c, ce) = straight(p, q);
            let got = hits(&c, &ce, &s, &se).unwrap_or_else(|e| panic!("{fast} {a} {e:?}"));
            same(&stretches(&got), &[[0.0, 1.0]]);
            if !v_side {
                let l = line(p, [q[0] - p[0], q[1] - p[1], q[2] - p[2]]);
                let ce = Extent1d::new(0.0, 1.0).unwrap();
                let got = hits(&l, &ce, &s, &se).unwrap_or_else(|e| panic!("{fast} {a} {e:?}"));
                same(&stretches(&got), &[[0.0, 1.0]]);
            }
        }
        for (a, b) in [(0.9, 0.9), (0.5, 0.99), (0.99, 0.5), (1.01, 0.0)] {
            let (p, q) = along(a, b);
            let (c, ce) = straight(p, q);
            no_far_hit(&c, &ce, &s, &se, &to);
            if !v_side {
                let l = line(p, [q[0] - p[0], q[1] - p[1], q[2] - p[2]]);
                no_far_hit(&l, &Extent1d::new(0.0, 1.0).unwrap(), &s, &se, &to);
            }
        }
    }
}

/// A short curve along the side, off the sheet and past the side (cb-review-1 P5), and one
/// that starts just inside the side at `0.9 tol` above the sheet and slowly leaves past it
/// (P6): no hit reaches farther than `tol` from the face (the branch before this read P5 as
/// an overlap 1.27 tol away, and P6's overlap ran on to 1.04 tol). At `0.5 tol` above the
/// sheet the leaving curve is within `tol` of the face to past the side, and stays an overlap
/// from its start to there (main reads it so).
#[test]
fn short_and_leaving_curves_by_the_side_have_no_far_hit() {
    for fast in [10.0, 100.0] {
        let (s, se) = flat(2.0, fast, 0.5, 1.0);
        let to = |p: Point3| to_rect(p, 1.0, fast);
        for len in [0.0005, 0.02] {
            for (a, b) in [(0.9, 0.9), (0.99, 0.5)] {
                let (x, y0) = (1.0 + a * TOL, 0.3 * fast);
                let (c, ce) = straight([x, y0, b * TOL], [x, y0 + len, b * TOL]);
                no_far_hit(&c, &ce, &s, &se, &to);
            }
        }
        for b in [0.5, 0.9] {
            let x0 = 1.0 - 1e-7;
            let (c, ce) = straight(
                [x0, 0.2 * fast, b * TOL],
                [x0 + 0.05 * 1e-4, 0.2 * fast + 0.05, b * TOL],
            );
            no_far_hit(&c, &ce, &s, &se, &to);
            if b == 0.5 {
                // within `tol` of the face from its start to past the side: it stays a hit
                let got = hits(&c, &ce, &s, &se).unwrap_or_else(|e| panic!("{fast}: {e:?}"));
                let run = stretches(&got);
                assert!(
                    run.len() == 1 && run[0][0] <= 4.0 * TOL && run[0][1] >= 0.02,
                    "{fast}: {got:?}"
                );
            }
        }
    }
}

/// A flat bilinear patch, `x = su * u` and `y = sv * v`, over `u` in `[0, eu]`, `v` in
/// `[0, ev]`.
fn flat(su: f64, sv: f64, eu: f64, ev: f64) -> (Surface, Extent2d) {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        [0.0, sv, 0.0],
        [su, 0.0, 0.0],
        [su, sv, 0.0],
    ];
    let n = NurbsSurface::new(k(), k(), Net::new(2, 2, pts).unwrap(), None).unwrap();
    (
        Surface::from(n),
        Extent2d::from_bounds(0.0, 0.0, eu, ev).unwrap(),
    )
}

/// A curve along a side of a flat patch `0.7 tol` past the side and `0.7 tol` above the sheet
/// is `0.99 tol` from the face. `|delta|` plus the feet's reach past the side, `1.4 tol`, does
/// not read it within `tol`, but the distance, at least `hypot(|delta|, reach)`, is not proved
/// past `tol` either: the answer is undecided, never none (row PF2739; clip-band-3 read none
/// here, main an overlap). Long (cb-review-1 P1) and short (P5) curves, on even and uneven
/// patches. At `0.9 tol` both ways (1.27 tol from the face) it is proved far: none.
#[test]
fn a_curve_within_tol_past_the_side_but_not_proved_on_it_is_never_none() {
    for fast in [0.02, 2.0, 100.0] {
        let (s, se) = flat(2.0, fast, 0.5, 1.0);
        let to = |p: Point3| to_rect(p, 1.0, fast);
        for (from, len) in [(0.2, 0.6 * fast), (0.3, 0.0005)] {
            let along = |a: f64, b: f64| {
                let (x, y0) = (1.0 + a * TOL, from * fast);
                straight([x, y0, b * TOL], [x, y0 + len, b * TOL])
            };
            let (c, ce) = along(0.7, 0.7);
            match hits(&c, &ce, &s, &se) {
                Err(SurfaceError::Undecided { .. }) => {}
                Ok(got) if !got.is_empty() && farthest(&c, &got, &to) <= 1.0 => {}
                other => panic!("{fast} {len}: {other:?}"),
            }
            let (c, ce) = along(0.9, 0.9);
            let got = hits(&c, &ce, &s, &se).unwrap_or_else(|e| panic!("{fast} {len}: {e:?}"));
            assert!(got.is_empty(), "{fast} {len}: {got:?}");
        }
    }
}

/// A curve whose nearest point is `least` tolerances from the face is hit where that is within
/// one and missed where it is not, and no hit runs farther from the face than the search reads
/// a distance to, a 64th of `tol` past it (row PF2812).
fn hit_as_near(
    (c, ce): &(Curve, Extent1d),
    (s, se): &(Surface, Extent2d),
    to: &dyn Fn(Point3) -> f64,
    say: &str,
) {
    let least = (0..=4000)
        .map(|i| ce.min() + (ce.max() - ce.min()) * f64::from(i) / 4000.0)
        .map(|t| to(c.point(t)))
        .fold(f64::INFINITY, f64::min)
        / TOL;
    let got = hits(c, ce, s, se).unwrap_or_else(|e| panic!("{say}: {least} from it, {e:?}"));
    assert_eq!(
        got.is_empty(),
        least > 1.0,
        "{say}: {least} from it, {got:?}"
    );
    let far = farthest(c, &got, to);
    assert!(
        far <= 1.0 + 1.0 / 64.0,
        "{say}: a hit {far} from it, {got:?}"
    );
}

/// A line in the plane of a flat patch past its corner, square to the diagonal: `a tol` past
/// both sides it is `a sqrt 2 tol` from the corner. Its feet pass both sides, and at
/// `a = 0.5` and `0.7` they were dropped unread, the answer none (row PF2812). Raised `b tol`
/// off the plane the distance is the root of the squares.
#[test]
fn a_line_past_a_corner_of_a_patch_is_hit_where_it_is_near_it() {
    for (su, sv) in [(2.0, 2.0), (2.0, 200.0), (200.0, 2.0)] {
        let face = flat(su, sv, 0.5, 0.5);
        let (xm, ym) = (su / 2.0, sv / 2.0);
        for (a, b) in [(0.5, 0.0), (0.7, 0.0), (0.5, 0.6), (0.9, 0.0), (0.7, 0.5)] {
            let (x, y, z) = (xm + a * TOL, ym + a * TOL, b * TOL);
            let c = straight([x - 0.01, y + 0.01, z], [x + 0.01, y - 0.01, z]);
            let to = |p: Point3| to_rect(p, xm, ym);
            hit_as_near(&c, &face, &to, &format!("{su} by {sv}, {a}, {b}"));
        }
    }
}

/// Curves by a side: along it and on past its end (a miss before), and out of the face across
/// it half a tolerance off the plane, whose hit ran to 1.077 `tol` (row PF2812).
#[test]
fn a_curve_past_a_side_is_hit_as_far_as_it_is_near_the_face() {
    for fast in [0.02, 2.0, 100.0] {
        let face = flat(2.0, fast, 0.5, 1.0);
        let to = |p: Point3| to_rect(p, 1.0, fast);
        for (a, b) in [(0.7, 0.7), (0.9, 0.5)] {
            let (x, z) = (1.0 + a * TOL, b * TOL);
            let c = straight([x, 0.9 * fast, z], [x, 0.9 * fast + 0.1, z]);
            hit_as_near(&c, &face, &to, &format!("{fast} along, {a}, {b}"));
        }
        let c = straight(
            [0.5, 0.3 * fast, 0.5 * TOL],
            [1.5, 0.3 * fast + 0.3, 0.5 * TOL],
        );
        hit_as_near(&c, &face, &to, &format!("{fast} out"));
    }
}

/// Along the side `x = 1` of the sheared patch `x = 2 u`, `y = 2 u + v / 50`. `|S_u|` is
/// `2 sqrt 2` but a unit of `u` moves off the side by 2 only, and the nearest point of the side
/// is not at the foot's own `v`: 0.99 `tol` off was a miss, 1.109 `tol` a hit (row PF2812).
#[test]
fn a_curve_along_a_side_of_a_sheared_patch_is_hit_where_it_is_near_it() {
    let clamped = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = vec![
        [0.0, 0.0, 0.0],
        [0.0, 0.02, 0.0],
        [2.0, 2.0, 0.0],
        [2.0, 2.02, 0.0],
    ];
    let n = NurbsSurface::new(clamped(), clamped(), Net::new(2, 2, net).unwrap(), None).unwrap();
    let face = (
        Surface::from(n),
        Extent2d::from_bounds(0.0, 0.0, 0.5, 1.0).unwrap(),
    );
    // the curve keeps clear of the side's ends
    let to = |p: Point3| fmath::hypot((p.x - 1.0).max(0.0), p.z);
    for (a, b) in [
        (0.5, 0.0),
        (0.99, 0.0),
        (0.7, 0.7),
        (0.5, 0.99),
        (1.01, 0.0),
    ] {
        let x = 1.0 + a * TOL;
        let c = straight([x, 1.004, b * TOL], [x, 1.016, b * TOL]);
        hit_as_near(&c, &face, &to, &format!("{a}, {b}"));
    }
}

/// A line whose end stands `1e-9` off the bilinear patch `z = x y / 10` over the unit square
/// and which leaves it at the slope `rise` meets it there and nowhere else: its height over the
/// patch is `1e-9 + rise s` a distance `s` along `x` from the end, never zero. The hit's `uv`
/// must be the end's foot, not a foot further along the line (PF6533: `0.0325` along the wall,
/// recorded as the accuracy of the vertex there), or where the line carried on past its end
/// crosses the patch, a rounding away: at `s = -1e-9 / rise`, `1e-9 |d| / rise` from the end
/// (`1.45e-9` at `rise = 1`), farther than the foot.
#[test]
fn a_line_ending_a_rounding_off_a_patch_meets_it_at_the_foot_of_its_end() {
    let clamped = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = vec![
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.1],
    ];
    let n = NurbsSurface::new(clamped(), clamped(), Net::new(2, 2, net).unwrap(), None).unwrap();
    let s = Surface::Nurbs(std::sync::Arc::new(n));
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let ce = Extent1d::new(0.0, 0.25).unwrap();
    for rise in [1e-2, 1.0] {
        // On the patch the line would run along `y = 1/2`, where `z = x / 20`.
        let end = Point3::new(0.5, 0.5, 0.025 + 1e-9);
        let d = Vec3::new(1.0, 0.0, 0.05 + rise);
        let from_end = Curve::Line(Line::new(end, d).unwrap());
        let to_end = Curve::Line(Line::new(end + d * 0.25, -d).unwrap());
        for (c, at) in [(from_end, 0.0), (to_end, 0.25)] {
            let got = hits(&c, &ce, &s, &se).unwrap();
            let [CurveSurfaceHit::Point { t, uv, .. }] = got.as_slice() else {
                panic!("rise {rise}, end {at}: {got:?}");
            };
            assert!((t - at).abs() <= 1e-15, "rise {rise}, end {at}: {got:?}");
            let gap = (s.point(*uv) - end).length();
            assert!(
                gap <= 1.001e-9 * d.length() / rise,
                "rise {rise}, end {at}: {gap:e} off, {got:?}"
            );
        }
    }
}

/// The foot of a line's end where the patch's `u` runs at almost no speed, or none: the flat
/// patch `z = 0` over `[-1, 1] x [0, 1]` with `x(u)` the cubic of control values
/// `-1, 1 - k, k - 1, 1`, whose speed at `u = 1/2` (`x = 0`) is `3 k / 2`. A foot step there is
/// short or overshoots (`k = 1e-3`), or its matrix is singular (`k = 0`). A line ending `1e-9`
/// over `x = 0`, whichever end that is, meets the patch there within the tolerance or the
/// search is undecided: never at another place (PF6533).
#[test]
fn a_line_ending_where_a_patch_stalls_is_met_at_its_end_or_undecided() {
    for k in [1e-1, 1e-3, 0.0] {
        let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = [-1.0, 1.0 - k, k - 1.0, 1.0]
            .iter()
            .flat_map(|&x| [[x, 0.0, 0.0], [x, 1.0, 0.0]])
            .collect();
        let n = NurbsSurface::new(u, v, Net::new(4, 2, net).unwrap(), None).unwrap();
        let s = Surface::Nurbs(std::sync::Arc::new(n));
        let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let ce = Extent1d::new(0.0, 0.25).unwrap();
        for rise in [1e-2, 1.0] {
            let end = Point3::new(0.0, 0.5, 1e-9);
            let d = Vec3::new(1.0, 0.0, rise);
            let from_end = Curve::Line(Line::new(end, d).unwrap());
            let to_end = Curve::Line(Line::new(end + d * 0.25, -d).unwrap());
            for (c, at) in [(from_end, 0.0), (to_end, 0.25)] {
                match hits(&c, &ce, &s, &se) {
                    Ok(got) => {
                        let [CurveSurfaceHit::Point { t, uv, .. }] = got.as_slice() else {
                            panic!("k {k}, rise {rise}, end {at}: {got:?}");
                        };
                        assert!((t - at).abs() <= 1e-15, "k {k}, rise {rise}: {got:?}");
                        let gap = (s.point(*uv) - end).length();
                        assert!(gap <= 1e-5, "k {k}, rise {rise}, end {at}: {gap:e} off");
                    }
                    // at a regular foot the end must be met
                    Err(e) => assert!(
                        k < 1e-1 && matches!(e, SurfaceError::Undecided { .. }),
                        "k {k}, rise {rise}, end {at}: {e:?}"
                    ),
                }
            }
        }
    }
}

/// The quarter of the wall of radius `r` over the first quadrant, `z` in `[0, 1]`, as a net
/// that runs on to `z = 2`, and the distance to it.
fn quarter(r: f64) -> ((Surface, Extent2d), impl Fn(Point3) -> f64) {
    let up = Vec3::new(0.0, 0.0, 1.0);
    let f = Frame::new(Point3::new(0.0, 0.0, 0.0), up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let wall: Surface = Cylinder::new(f, Length::from_mm(r), Sense::Forward)
        .unwrap()
        .into();
    let turn = r * TAU / 4.0;
    let whole = Extent2d::from_bounds(0.0, 0.0, turn, 2.0).unwrap();
    let n = Surface::from(wall.to_nurbs(&whole).unwrap());
    let to = move |p: Point3| {
        let up = (p.z - 1.0).max(-p.z).max(0.0);
        let round = if p.x >= 0.0 && p.y >= 0.0 {
            fmath::hypot(p.x, p.y) - r
        } else {
            fmath::hypot(p.x - r, p.y).min(fmath::hypot(p.x, p.y - r))
        };
        fmath::hypot(round, up)
    };
    ((n, Extent2d::from_bounds(0.0, 0.0, turn, 1.0).unwrap()), to)
}

/// Past the side `x = 0` of a round wall, `a tol` off the side and `b tol` off the wall: along
/// the side, and across the corner at its top. Before, half a tolerance past the side was
/// none, and a line up the wall and off its rim was hit farther than `tol` from it (row PF2812).
#[test]
fn a_curve_past_a_side_of_a_round_wall_is_hit_where_it_is_near_it() {
    for r in [0.05, 1.0, 50.0] {
        let (face, to) = quarter(r);
        for (a, b) in [
            (0.5, 0.0),
            (0.9, 0.0),
            (0.7, 0.7),
            (0.3, 0.9),
            (0.9, 0.3),
            (1.2, 0.0),
        ] {
            for side in [1.0, -1.0] {
                let (off, x, y) = (a * TOL, -a * TOL, r + side * b * TOL);
                for (from, till) in [(0.2, 0.8), (0.3, 0.31)] {
                    let c = straight([x, y, from], [x, y, till]);
                    hit_as_near(&c, &face, &to, &format!("r {r} side {a}, {b} {side}"));
                }
                for (dx, dz) in [(1.0, 1.0), (1.0, 0.2), (0.2, 1.0)] {
                    let (dx, dz) = (dx * 0.01 * r, dz * 0.01 * r);
                    let c = straight([x - dx, y, 1.0 + off + dz], [x + dx, y, 1.0 + off - dz]);
                    let say = format!("r {r} corner {a}, {b} {side}, {dx} {dz}");
                    hit_as_near(&c, &face, &to, &say);
                }
            }
        }
        for b in [0.3, -0.3, 0.9, -0.9] {
            let (x, y) = (
                (r + b * TOL) * fmath::cos(0.4),
                (r + b * TOL) * fmath::sin(0.4),
            );
            // leaning a little off the ruling, along the wall
            let c = straight([x, y, 0.6], [x + 1e-4 * y, y - 1e-4 * x, 1.4]);
            hit_as_near(&c, &face, &to, &format!("r {r} up and out, {b}"));
        }
        // tangent to the wall at 45 degrees, half a tolerance over its rim: `b` inside it, the
        // line is near it on two stretches, whose ends are within the 64th
        for (b, tilt) in [(0.95, 0.0), (-0.95, 0.0), (-0.95, 1e-3), (0.0, 0.3)] {
            let (q, len) = ((r + b * TOL) * core::f64::consts::FRAC_1_SQRT_2, 0.4 * r);
            let (d, up) = (len * core::f64::consts::FRAC_1_SQRT_2, 1.0 + 0.5 * TOL);
            let c = straight(
                [q + d, q - d, up - tilt * len],
                [q - d, q + d, up + tilt * len],
            );
            hit_as_near(&c, &face, &to, &format!("r {r} by the rim, {b} {tilt}"));
        }
    }
}

/// A curve that starts beside a side of a round wall, half a tolerance off it, and leaves it
/// steeply, on a parameter interval far from 0: the overlap ends no farther from the wall than a
/// 64th past `tol`, whichever way the curve runs. The ends were placed to a 64th and a pad of some
/// roundings of `t`, 1.4e-8 at `t = 1e6`, nearly a 64th more (review of row PF2812).
#[test]
fn an_overlap_ends_within_a_64th_of_the_tolerance_at_any_parameter() {
    let r = 1.0;
    let (face, to) = quarter(r);
    let mut bad = Vec::new();
    for start in [0.0, 1.0e6, 1.0e6 + 1.0 / 3.0, -3.0e6, 7.7e6] {
        for (rise, off) in [(1.0, 0.4), (0.83, 0.5), (1.37, 0.5), (-0.7, 0.3)] {
            // `rise` off the wall and four times that up it, for each unit of `t`
            let at = |s: f64| {
                let y = r + 0.5 * TOL * f64::signum(rise) + rise * s;
                [-off * TOL, y, 0.3 + 4.0 * rise.abs() * s]
            };
            // the distance is `tol` where the height off the wall is this
            let high = f64::sqrt(1.0 - off * off) * TOL;
            let len = (high - 0.5 * TOL) / f64::abs(rise);
            for back in [false, true] {
                let mut p = vec![at(0.0), at(0.5), at(1.0)];
                if back {
                    p.reverse();
                }
                let (a, b) = (start, start + 1.0);
                let k = KnotVector::new(2, vec![a, a, a, b, b, b]).unwrap();
                let c: Curve = NurbsCurve::new(k, p, None).unwrap().into();
                let ce = Extent1d::new(a, b).unwrap();
                let say = format!("from {start}, rise {rise}, {off} off, back {back}");
                let got =
                    hits(&c, &ce, &face.0, &face.1).unwrap_or_else(|e| panic!("{say}: {e:?}"));
                let [CurveSurfaceHit::Overlap { t }] = got[..] else {
                    bad.push(format!("{say}: {got:?}"));
                    continue;
                };
                let (lo, hi) = (t.min(), t.max());
                // past a side the distance is read to a 64th of `tol` from below too
                let slack = TOL / 64.0 / rise.abs() + 4.0 * f64::EPSILON * start.abs();
                let (end, till) = if back {
                    (hi - b, b - lo)
                } else {
                    (lo - a, hi - a)
                };
                let far = farthest(&c, &got, &to);
                if end != 0.0 || till < len - slack || far > 1.0 + 1.0 / 64.0 {
                    bad.push(format!("{say}: {till:e} of {len:e}, {far} off, {got:?}"));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// A line in the plane of a round wall's bottom edge, tangent to that edge at the wall's
/// corner: within `tol` of the wall from `sqrt(2 r tol)` before the corner to the corner, and
/// off it past there. It reads the same whichever way the last bits of its height fall, and
/// on the wall's mirror image: before, a rounding inside the edge made it one touch and a
/// rounding past it an overlap, and a Boolean with an edge along two such walls that meet at
/// the corner refused (row PF2812).
#[test]
fn a_line_touching_an_edge_at_its_corner_reads_alike_whichever_way_it_rounds() {
    let r = 30.0;
    let (face, _) = quarter(r);
    let reach = (2.0 * r * TOL).sqrt() / 30.0;
    for z in [-1e-10, -1e-16, 0.0, 1e-16, 1e-10] {
        for back in [false, true] {
            // tangent at the wall's end `(0, r, 0)`, and at its start `(r, 0, 0)`
            for (at, along) in [([0.0, r], [1.0, 0.0]), ([r, 0.0], [0.0, 1.0])] {
                let s = if back { -15.0 } else { 15.0 };
                let a = Point3::new(at[0] - s * along[0], at[1] - s * along[1], z);
                let d = Vec3::new(2.0 * s * along[0], 2.0 * s * along[1], 0.0);
                let c: Curve = Line::new(a, d).unwrap().into();
                let ce = Extent1d::new(0.0, 1.0).unwrap();
                let got = hits(&c, &ce, &face.0, &face.1).unwrap();
                let [[lo, hi]] = stretches(&got)[..] else {
                    panic!("{z} {back} {at:?}: {got:?}");
                };
                let (from, till) = if back {
                    (0.5 - reach, 0.5)
                } else {
                    (0.5, 0.5 + reach)
                };
                let near = 2.0 * TOL / 30.0 + reach / 64.0;
                assert!(
                    (lo - from).abs() <= near && (hi - till).abs() <= near,
                    "{z} {back} {at:?}: {got:?}, within tol over [{from}, {till}]"
                );
            }
        }
    }
}

/// A line along the side `v = 0` of a patch that ends at the corner of the part searched, or
/// passes it: within `tol` past the corner's other side, its feet are within a rounding of the
/// side's line. It is one contact at the corner, never undecided (row PF2812).
#[test]
fn a_line_along_a_side_to_the_corner_of_the_part_searched_is_decided() {
    let ((s, whole), _) = quarter(1.0);
    let turn = whole.x_interval().max();
    let part = Extent2d::from_bounds(0.4 * turn, 0.3, turn, 1.0).unwrap();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let f = Frame::new(Point3::new(0.0, 0.0, 0.3), up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let rim: Curve = Circle::new(f, Length::from_mm(1.0), Sense::Forward)
        .unwrap()
        .into();
    // the net's `u` is not the angle
    let at = s.point(Point2::new(0.4 * turn, 0.3));
    let corner = fmath::atan2(at.y, at.x);
    let ce = Extent1d::new(0.1, corner).unwrap();
    let got = hits(&rim, &ce, &s, &part).unwrap();
    let far = got
        .iter()
        .map(|h| match h {
            CurveSurfaceHit::Overlap { t } => corner - t.min(),
            CurveSurfaceHit::Point { t, .. } => corner - t,
        })
        .fold(0.0, f64::max);
    assert!(
        !got.is_empty() && far <= TOL * (1.0 + 1.0 / 32.0),
        "{got:?}"
    );
}

/// A flat patch leaning by its own width, its net crowded to one side: the corner at `(1, 2)` is
/// an acute 45 degrees, its sides `x = 1` and `y = 1 + x`. A line across the corner has its
/// nearest foot past `x = 1` alone, on the line of the other side, and the corner itself is the
/// point of the patch nearest it: `a sqrt 2` off for a line through `(1 + a, 2 + a)` along
/// `(1, -1)`. Read past the one side, whose line is only `a` off, a line 1.27 tolerances from
/// the patch was left undecided (row PF7063). One within a 64th of the tolerance may be undecided:
/// the distance is read to that. The patch turned half round reads alike.
#[test]
fn a_line_past_an_acute_corner_is_read_from_the_corner() {
    let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    for turn in [1.0, -1.0] {
        let mut pts = Vec::new();
        for x in [0.0, 0.1, 1.0] {
            for y in [0.0, 0.9, 1.0] {
                pts.push([turn * (x - 1.0), turn * (y + x - 2.0), 0.0]);
            }
        }
        let net = Net::new(3, 3, pts).unwrap();
        let s = Surface::from(NurbsSurface::new(k(), k(), net, None).unwrap());
        for (a, near) in [
            (0.5, true),
            (0.65, true),
            (0.72, false),
            (0.9, false),
            (1.2, false),
        ] {
            for l in [0.01, 0.4] {
                let m = turn * a * TOL;
                let (c, ce) = straight([m - l, m + l, 0.0], [m + l, m - l, 0.0]);
                let got = hits(&c, &ce, &s, &se)
                    .unwrap_or_else(|e| panic!("turn {turn} a {a} l {l}: {e:?}"));
                assert_eq!(!got.is_empty(), near, "turn {turn} a {a} l {l}: {got:?}");
            }
        }
    }
}

/// A line past the corner, and one past the rim, of a quarter wall that crosses the wall's
/// surface only where it is continued past the side: it comes down past the rim's height `b`
/// tolerances off the wall, its least distance to the face, and leaves the tolerance from there
/// without turning. The stretch was found and then answered as none at `b = 0.95` (row PF7063).
/// At 1.05 there is no hit.
#[test]
fn a_line_that_crosses_a_wall_past_its_side_is_hit_where_it_is_near_the_wall() {
    let q = core::f64::consts::FRAC_1_SQRT_2;
    for r in [0.05, 1.0, 50.0] {
        let ((s, se), to) = quarter(r);
        for (b, l) in [(0.95, 0.01), (0.95, 0.3), (1.05, 0.01), (1.05, 0.3)] {
            let (y, z, l) = (r + b * TOL, 1.0 + 0.5 * TOL, l * r);
            let corner = straight([-l, y, z + 0.2 * l], [l, y, z - 0.2 * l]);
            let rim = straight(
                [q * (y + l), q * (y - l), z - 0.3 * l],
                [q * (y - l), q * (y + l), z + 0.3 * l],
            );
            for (at, (c, ce)) in [("corner", corner), ("rim", rim)] {
                let say = format!("r {r}, {at}, {b}, {l}");
                let got = hits(&c, &ce, &s, &se).unwrap_or_else(|e| panic!("{say}: {e:?}"));
                assert_eq!(!got.is_empty(), b < 1.0, "{say}: {got:?}");
                let far = farthest(&c, &got, &to);
                assert!(far <= 1.0 + 1.0 / 64.0, "{say}: {far} off, {got:?}");
            }
        }
    }
}

/// A line that crosses the plane of a flat patch `a tol` past both sides of its corner, square to
/// the diagonal, passes the corner at `a sqrt 2 tol`: the crossing lay within the coincidence of
/// each side and was a hit at 1.27 tolerances (row PF2812).
#[test]
fn a_line_that_crosses_the_plane_past_a_corner_is_hit_only_within_the_tolerance_of_it() {
    let face = flat(2.0, 2.0, 0.5, 0.5);
    for (a, l) in [(0.5, 0.01), (0.9, 0.01), (0.5, 0.4), (0.9, 0.4)] {
        let x = 1.0 + a * TOL;
        let c = straight([x - l, x + l, -0.001 * l], [x + l, x - l, 0.001 * l]);
        let to = |p: Point3| to_rect(p, 1.0, 1.0);
        hit_as_near(&c, &face, &to, &format!("{a}, {l}"));
    }
}

/// The patch over `x` in `[0, 5]` and `y` in `[-25, 25]` through the rows at `y` and `z = f(x, y)`,
/// with a knot at `y = 0`: of degree `d` along `y`, and with its parameters the other way round.
fn knotted(d: usize, ys: &[f64], f: impl Fn(f64, f64) -> f64) -> [(Surface, Extent2d); 2] {
    let n = ys.len();
    let at = |i: usize, j: usize| {
        let (x, y) = (5.0 * i as f64, ys[j]);
        [x, y, f(x, y)]
    };
    let mut knots = vec![0.0; d + 1];
    knots.push(0.5);
    knots.extend(vec![1.0; d + 1]);
    let long = || KnotVector::new(d, knots.clone()).unwrap();
    let short = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let along = (0..n).flat_map(|j| [at(0, j), at(1, j)]).collect();
    let across = (0..2).flat_map(|i| (0..n).map(move |j| (i, j)));
    let across = across.map(|(i, j)| at(i, j)).collect();
    [
        NurbsSurface::new(long(), short(), Net::new(n, 2, along).unwrap(), None),
        NurbsSurface::new(short(), long(), Net::new(2, n, across).unwrap(), None),
    ]
    .map(|s| {
        let s = Surface::Nurbs(s.unwrap().into());
        let se = bounds(&s, 1.0);
        (s, se)
    })
}

/// The saddle `z = x y / 100`, smooth over its knot line.
fn knotted_saddle() -> [(Surface, Extent2d); 2] {
    knotted(2, &[-25.0, -12.5, 12.5, 25.0], |x, y| x * y / 100.0)
}

/// The roof `z = -|y| / 2`, its ridge the knot line.
fn ridge() -> [(Surface, Extent2d); 2] {
    knotted(1, &[-25.0, 0.0, 25.0], |_, y| -0.5 * y.abs())
}

/// A line lying in a patch, across it and out over both its sides, along the knot line at its
/// middle and beside it: one overlap, the tolerance past each side at most. Along the knot line
/// the feet just past a side lay across it, in neither patch, and the call was undecided (row
/// PF8784).
#[test]
fn a_line_along_a_knot_line_overlaps_the_patch_to_its_sides() {
    let faces = knotted_saddle().map(|f| (f, &[0.0, 1.0, -7.0][..], 0.01));
    let creased = ridge().map(|f| (f, &[0.0][..], 0.0));
    for ((s, se), ys, slope) in faces.iter().chain(&creased) {
        for &y in *ys {
            for (a, b) in [(25.0, -25.0), (-25.0, 25.0), (25.0, 2.0), (2.0, -25.0)] {
                let (c, ce) = straight([a, y, slope * a * y], [b, y, slope * b * y]);
                let say = format!("y {y}, from {a} to {b}, slope {slope}");
                let got = hits(&c, &ce, s, se).unwrap_or_else(|e| panic!("{say}: {e:?}"));
                let [CurveSurfaceHit::Overlap { t }] = got.as_slice() else {
                    panic!("{say}: {got:?}");
                };
                let x = [t.min(), t.max()].map(|t| c.point(t).x);
                let (lo, hi) = (x[0].min(x[1]), x[0].max(x[1]));
                let (from, to) = (a.min(b).max(0.0), a.max(b).min(5.0));
                assert!((lo - from).abs() <= 1.1 * TOL, "{say}: from {lo}");
                assert!((hi - to).abs() <= 1.1 * TOL, "{say}: to {hi}");
            }
        }
    }
}

/// A line through a point of the knot line, across the patch: one hit there, in the patch, on its
/// side and half a tolerance past it, on a smooth knot line and on a ridge, where the two patches
/// have a normal each. None at two tolerances past the side.
#[test]
fn a_line_across_a_knot_line_is_hit_once() {
    for (s, se) in knotted_saddle().iter().chain(&ridge()) {
        for x in [2.0, 5.0 - 0.5 * TOL, 5.0, 5.0 + 0.5 * TOL, 5.0 + 2.0 * TOL] {
            for d in [[0.0, 0.0, 1.0], [0.0, 0.3, 1.0], [0.0, -0.3, 1.0]] {
                let (c, ce) = straight([x - d[0], -d[1], -d[2]], [x + d[0], d[1], d[2]]);
                let say = format!("x {x}, along {d:?}");
                let got = hits(&c, &ce, s, se).unwrap_or_else(|e| panic!("{say}: {e:?}"));
                assert_eq!(got.len(), usize::from(x < 5.0 + TOL), "{say}: {got:?}");
                for h in &got {
                    let CurveSurfaceHit::Point { point, .. } = h else {
                        panic!("{say}: {got:?}");
                    };
                    let off = point.distance(Point3::new(x, 0.0, 0.0));
                    assert!(off <= 2.0 * TOL, "{say}: {off} off, {got:?}");
                }
            }
        }
    }
}

/// A line half a tolerance past the side of a face that is flat up to a crease and falls away
/// past it, across the crease, `0.4` tolerances above the flat part there: it lies along the flat
/// part and leaves at the crease. The flat part continued past the crease stays within `0.71`
/// tolerances of it to its end, and the face there is 0.05 mm away: no overlap reaches it (t2's
/// review of PF8784).
#[test]
fn a_line_past_the_side_of_a_creased_face_leaves_it_at_the_crease() {
    let faces = knotted(1, &[-25.0, 0.0, 25.0], |x, y| {
        -0.1 * y.max(0.0) * (1.0 + 0.00001 * x)
    });
    let at = |y: f64| [5.0 + 0.5 * TOL, y, (0.4 + 0.1 * y) * TOL];
    for (s, se) in &faces {
        for (a, b) in [(-1.0, 1.0), (1.0, -1.0), (-1.0, 0.3), (0.7, -1.0)] {
            let (c, ce) = straight(at(a), at(b));
            let say = format!("from {a} to {b}");
            let got = hits(&c, &ce, s, se).unwrap_or_else(|e| panic!("{say}: {e:?}"));
            let [CurveSurfaceHit::Overlap { t }] = got.as_slice() else {
                panic!("{say}: {got:?}");
            };
            let y = [t.min(), t.max()].map(|t| c.point(t).y);
            let (lo, hi) = (y[0].min(y[1]), y[0].max(y[1]));
            assert!(lo == -1.0, "{say}: from {lo}");
            assert!(hi.abs() <= 10.0 * TOL, "{say}: to {hi}");
        }
    }
}

/// A quarter round of radius 8 in `z = 0` ending at the origin along `y`, ruled to its copy
/// moved by `to`: a loft's corner wall, its rulings along `to`.
fn corner_wall(to: [f64; 3]) -> Surface {
    let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = [[8.0, -8.0, 0.0], [0.0, -8.0, 0.0], [0.0, 0.0, 0.0]]
        .into_iter()
        .flat_map(|p: [f64; 3]| [[p[0] + to[0], p[1] + to[1], p[2] + to[2]], p])
        .collect();
    let half = 0.5_f64.sqrt();
    let weights = Net::new(3, 2, vec![1.0, 1.0, half, half, 1.0, 1.0]).unwrap();
    NurbsSurface::new(u, v, Net::new(3, 2, points).unwrap(), Some(weights))
        .unwrap()
        .into()
}

/// A line leaving a corner wall in its tangent plane, the wall's rulings at 58 down to 27
/// degrees to it (from 35 on no box down to the tolerance once proved the line's foot).
#[test]
fn a_line_leaving_a_skew_corner_wall_along_its_section_touches_it_once() {
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let ce = Extent1d::new(0.0, 24.0).unwrap();
    let c = line([0.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    for to in [
        [1.0, 2.0, 3.0],
        [1.0, 2.0, 1.5],
        [1.0, 2.0, 1.0],
        [0.0, 2.0, 1.0],
        [1.0, 2.0, 0.5],
    ] {
        let h = hits(&c, &ce, &corner_wall(to), &se).unwrap_or_else(|e| panic!("{to:?}: {e}"));
        let [(t, p, contact)] = points(&h)[..] else {
            panic!("{to:?}: {h:?}");
        };
        assert!(
            t <= TOL && p.distance(Point3::ORIGIN) <= TOL,
            "{to:?}: {h:?}"
        );
        assert_eq!(contact, Contact::Tangent, "{to:?}");
    }
}

/// A side that leaves the line and comes back along it nine tenths of the tolerance off, of walls
/// skew to it: the feet there lie past the side by more than the tolerance along the wall, the
/// side itself does not. That second contact is found or the call undecided, never passed over.
#[test]
fn a_second_contact_past_a_skew_walls_side_is_not_passed_over() {
    let side = [[0.0, 0.0], [7.0, -9.0], [13.0, -0.9], [20.0, -0.9]];
    let ce = Extent1d::new(0.0, 48.0 * TOL).unwrap();
    let se = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    for lean in [
        [100.0, 50.0, 30.0],
        [100.0, 10.0, 30.0],
        [100.0, 5.0, 10.0],
        [100.0, 50.0, 3.0],
    ] {
        let points = [lean, [0.0; 3]]
            .iter()
            .flat_map(|l| side.map(|[x, y]| [x - l[0], y - l[1], -l[2]]))
            .map(|p| p.map(|x| x * TOL))
            .collect();
        let s = Surface::from(
            NurbsSurface::new(
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
                Net::new(2, 4, points).unwrap(),
                None,
            )
            .unwrap(),
        );
        for (o, d) in [(-3.0, 1.0), (45.0, -1.0)] {
            let got = hits(&line([o * TOL, 0.0, 0.0], [d, 0.0, 0.0]), &ce, &s, &se);
            let t = (20.0 - o) * d * TOL;
            let found = |h: &CurveSurfaceHit| match h {
                CurveSurfaceHit::Point { t: at, .. } => (at - t).abs() <= TOL,
                CurveSurfaceHit::Overlap { t: over } => {
                    over.min() - TOL <= t && t <= over.max() + TOL
                }
            };
            match got {
                Err(SurfaceError::Undecided { .. }) => {}
                Ok(h) => assert!(h.iter().any(found), "{lean:?} from {o}: {h:?}"),
                Err(e) => panic!("{lean:?} from {o}: {e:?}"),
            }
        }
    }
}

/// A closed tube flaring along `u`, its section a cubic ring round `v` whose ends join in a
/// seam and its middle row at `mid` of its length, with its ring at `u = u0` scaled by
/// `1 + off`.
fn flared_tube(r: f64, [mid, flare]: [f64; 2], u0: f64, off: f64) -> (Surface, Curve) {
    let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut knots = vec![0.0; 4];
    knots.extend([0.25, 0.25, 0.25, 0.5, 0.5, 0.5, 0.75, 0.75, 0.75]);
    knots.extend([1.0; 4]);
    let v = KnotVector::new(3, knots).unwrap();
    // the four quarter arcs' cubics
    let h = 4.0 / 3.0 * (2.0_f64.sqrt() - 1.0);
    let mut ring: Vec<[f64; 2]> = Vec::new();
    for turn in [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]] {
        ring.extend(
            [[1.0, 0.0], [1.0, h], [h, 1.0]]
                .map(|[x, y]| [x * turn[0] - y * turn[1], x * turn[1] + y * turn[0]]),
        );
    }
    ring.push([1.0, 0.0]);
    let row = |z: f64, r: f64| {
        ring.iter()
            .map(|p| [p[0] * r, p[1] * r, z])
            .collect::<Vec<_>>()
    };
    let long = 6.0 * r;
    let rows = [
        row(0.0, r),
        row(mid * long, r * (1.0 + 0.2 * flare)),
        row(long, r * (1.0 + flare)),
    ];
    let w = [(1.0 - u0) * (1.0 - u0), 2.0 * u0 * (1.0 - u0), u0 * u0];
    let at = |p: usize| {
        let c = |i: usize| (0..3).map(|j| w[j] * rows[j][p][i]).sum::<f64>();
        [c(0) * (1.0 + off), c(1) * (1.0 + off), c(2)]
    };
    let ring = NurbsCurve::new(v.clone(), (0..13).map(at).collect(), None).unwrap();
    let net = Net::new(3, 13, rows.concat()).unwrap();
    (
        NurbsSurface::new(u, v, net, None).unwrap().into(),
        ring.into(),
    )
}

/// A tube's ring along a side of a face that ends at the tube's seam, read from the seam on: it
/// meets the face at the seam's corner alone (it was an overlap running on past the face, or
/// undecided, by which side of the foot box the proof closed on first).
#[test]
fn a_ring_past_the_seam_a_face_ends_at_meets_it_at_the_seam_alone() {
    let shapes = [
        [0.5, 0.1],
        [0.1, 0.1],
        [0.02, 0.1],
        [0.02, 1.0],
        [0.0, 0.5],
        [0.01, -0.5],
    ];
    let mut wrong = Vec::new();
    for (u0, r) in [0.02, 0.04, 0.1].map(|u| [(u, 10.0), (u, 100.0)]).concat() {
        for shape in shapes {
            for off in [0.0, 1e-9, 1e-8] {
                let (s, c) = flared_tube(r, shape, u0, off / r);
                let se = Extent2d::from_bounds(u0, 0.75, 1.0 - u0, 1.0).unwrap();
                let ce = Extent1d::new(0.0, 0.25).unwrap();
                let got = hits(&c, &ce, &s, &se);
                let at_seam = |h: &CurveSurfaceHit| {
                    let last = match h {
                        CurveSurfaceHit::Point { point, .. } => *point,
                        CurveSurfaceHit::Overlap { t } => c.point(t.max()),
                    };
                    last.distance(c.point(0.0)) <= 2.0 * TOL
                };
                if !got
                    .as_ref()
                    .is_ok_and(|h| !h.is_empty() && h.iter().all(at_seam))
                {
                    wrong.push(format!(
                        "side {u0} r {r} shape {shape:?} off {off:e}: {got:?}"
                    ));
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} tubes:\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}

/// A line through a round wall at a slight angle, crossing it at the rim, or a tenth of the
/// tolerance past it or inside: it meets the wall once, inside at the crossing and past the rim
/// at the line's point nearest the rim. Every line that does not is counted: the two of `STILL`
/// are read as an overlap about that point, which is wrong.
#[test]
fn a_line_through_a_round_wall_beside_its_rim_meets_it_once() {
    const STILL: [&str; 2] = [
        "r 1 at 0.3 steep 0.02 climb 0.45 past 0.1",
        "r 1 at 0.9 steep 0.02 climb 0.45 past 0.1",
    ];
    let (mut wrong, mut still) = (Vec::new(), Vec::new());
    let mut lines = 0;
    for (r, angle) in [(1.0, 0.3), (1.0, 0.9), (10.0, 0.3), (10.0, 0.9)] {
        let ((s, se), _) = quarter(r);
        let (x, y) = (fmath::cos(angle), fmath::sin(angle));
        for steep in [0.005, 0.02, 0.1] {
            for climb in [0.0, 0.1, 0.3, -0.3, 0.45] {
                for past in [0.1, 1e-3, -0.1] {
                    let dir = Vec3::new(x * steep - y, y * steep + x, climb * steep);
                    let p = Point3::new(r * x, r * y, -past * TOL);
                    // short of the round's second meeting, `2 r steep` back
                    let half = r * steep;
                    let o = p - dir * half;
                    let c = line([o.x, o.y, o.z], [dir.x, dir.y, dir.z]);
                    let ce = Extent1d::new(0.0, 2.0 * half).unwrap();
                    // The nearest point, from the line and the rim alone, not from an answer:
                    // least of `(steep x)^2 + (climb steep x - past)^2`, `x` along the line.
                    let on = past.max(0.0) * TOL * climb / (steep * (1.0 + climb * climb));
                    let want = p + dir * on;
                    let got = hits(&c, &ce, &s, &se);
                    let once = got.as_ref().is_ok_and(|h| {
                        matches!(h[..], [CurveSurfaceHit::Point { point, .. }]
                            if point.distance(want) <= 3.0 * TOL)
                    });
                    lines += 1;
                    let name = format!("r {r} at {angle} steep {steep} climb {climb} past {past}");
                    if once {
                        continue;
                    }
                    if STILL.contains(&name.as_str())
                        && matches!(got.as_deref(), Ok([CurveSurfaceHit::Overlap { .. }]))
                    {
                        still.push(name);
                    } else {
                        wrong.push(format!("{name}: {got:?}"));
                    }
                }
            }
        }
    }
    let count = wrong.len() + still.len();
    assert!(
        wrong.is_empty(),
        "{count} of {lines} lines:\n{}",
        wrong.join("\n")
    );
    assert_eq!(still, STILL, "a line of `STILL` is right now: take it out");
}

/// A line that goes through the wall at so slight an angle that it is within half the tolerance
/// of the rim to both its ends lies along the rim.
#[test]
fn a_line_within_the_tolerance_of_a_rim_to_both_its_ends_overlaps_it() {
    for r in [1.0, 10.0] {
        let ((s, se), _) = quarter(r);
        let (x, y) = (fmath::cos(0.9), fmath::sin(0.9));
        for steep in [0.005, 0.02] {
            for climb in [0.0, 0.3] {
                for past in [0.1, 1e-3] {
                    let dir = Vec3::new(x * steep - y, y * steep + x, climb * steep);
                    let half = 0.5 * TOL / steep;
                    let o = Point3::new(r * x, r * y, -past * TOL) - dir * half;
                    let ce = Extent1d::new(0.0, 2.0 * half).unwrap();
                    let got = hits(&line([o.x, o.y, o.z], [dir.x, dir.y, dir.z]), &ce, &s, &se);
                    let whole = got.as_ref().is_ok_and(|h| {
                        matches!(h[..], [CurveSurfaceHit::Overlap { t }]
                            if t.min() <= TOL && t.max() >= 2.0 * half - TOL)
                    });
                    assert!(
                        whole,
                        "r {r} steep {steep} climb {climb} past {past}: {got:?}"
                    );
                }
            }
        }
    }
}
