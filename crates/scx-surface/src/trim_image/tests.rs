// Written for solidcorex. Apache-2.0.
//! The pin's bound tests (`nurbs::b_spline_curve::p3`'s `radius_clears_on_surface` cases),
//! on scx's surfaces: each truth is closed form (a parabola's apex, a latitude circle's
//! radius, a great circle's).

use std::f64::consts::PI;
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};

use super::{
    HEADING_PIECES, ImageBound, ImageRefusal, STRETCH_SLIVER_ULPS, certify_heading, certify_image,
    certify_stretch,
};
use crate::{Plane, Sphere, Surface};

/// The bilinear NURBS patch over the unit square spanning `x` by `y`.
fn patch(x: f64, y: f64) -> Surface {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(
        2,
        2,
        vec![[0.0, 0.0, 0.0], [0.0, y, 0.0], [x, 0.0, 0.0], [x, y, 0.0]],
    )
    .unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(k(), k(), net, None).unwrap()))
}

/// One Bezier piece through `pts` on `[0, 1]`.
fn bezier(pts: &[[f64; 2]]) -> NurbsCurve<2> {
    let p = pts.len() - 1;
    let mut knots = vec![0.0; p + 1];
    knots.extend(vec![1.0; p + 1]);
    NurbsCurve::new(KnotVector::new(p, knots).unwrap(), pts.to_vec(), None).unwrap()
}

/// A quadratic through `pts` on the full knot vector `knots`.
fn quadratic(pts: &[[f64; 2]], knots: &[f64]) -> NurbsCurve<2> {
    NurbsCurve::new(
        KnotVector::new(2, knots.to_vec()).unwrap(),
        pts.to_vec(),
        None,
    )
    .unwrap()
}

fn radius(trim: &NurbsCurve<2>, s: &Surface, lo: f64, hi: f64, tol: f64) -> bool {
    certify_image(trim, s, lo, hi, ImageBound::Radius(tol)).is_ok()
}

/// The r 6 sphere about the origin, its poles on z.
fn sphere() -> (Surface, Sphere) {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let s = Sphere::new(f, Length::from_mm(6.0), Sense::Forward).unwrap();
    (Surface::Sphere(s), s)
}

/// The (u, v) of longitude `lon` and latitude `lat` (radians) on the sphere.
fn lon_lat(s: &Sphere, lon: f64, lat: f64) -> [f64; 2] {
    let p = s.from_step(Point2::new(lon, lat));
    [p.x, p.y]
}

/// On a patch spanning 600 x 3 over the unit square, the quadratic trim whose image has the
/// control points `(-1, 1) (0, -1) (1, 1)` about the centre (a parabola 200 times as
/// narrow in (u, v) as on the patch) has its least radius, `a^2 / 2b = 0.5`, at its apex.
/// It clears 0.25 over the whole trim and does not clear 1 (as at the pin, refused for the
/// piece budget).
#[test]
fn a_trim_on_a_plane_clears_the_radius_of_its_image() {
    let s = patch(600.0, 3.0);
    let at = |x: f64, y: f64| [0.5 + x / 600.0, 0.5 + y / 3.0];
    let trim = bezier(&[at(-1.0, 1.0), at(0.0, -1.0), at(1.0, 1.0)]);
    assert!(radius(&trim, &s, 0.0, 1.0, 0.25));
    // Not cleared: the pieces about the apex halve until the piece budget runs out.
    let got = certify_image(&trim, &s, 0.0, 1.0, ImageBound::Radius(1.0));
    assert_eq!(got, Err(ImageRefusal::TooManyPieces));
}

/// The same parabola on the analytic plane, in its own millimetres: through the plane's
/// exact net, it clears 0.25 and does not clear 1.
#[test]
fn a_trim_on_the_analytic_plane_clears_the_radius_of_its_image() {
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let mm = bezier(&[[-1.0, 1.0], [0.0, -1.0], [1.0, 1.0]]);
    assert!(radius(&mm, &plane, 0.0, 1.0, 0.25));
    assert!(!radius(&mm, &plane, 0.0, 1.0, 1.0));
}

/// TG25 (the piece budget, `TooManyPieces`): the pin has no test aimed at it. On the analytic
/// plane (millimetres, exact net) the parabola `(-1, 1) (0, -1) (1, 1)` has its least radius
/// `a^2 / 2b = 0.5` at its apex, in closed form. A tolerance equal to it can never be
/// cleared at the apex (the pieces about it halve and halve) and runs the 4096-piece budget
/// out before the 64 halvings: [`ImageRefusal::TooManyPieces`]. One 1 % below, and the
/// nearest tolerances either side, clear within the budget; one 1 % above is refused as
/// not cleared or as over budget, never certified.
#[test]
fn a_radius_equal_to_the_apex_radius_runs_out_the_piece_budget() {
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let trim = bezier(&[[-1.0, 1.0], [0.0, -1.0], [1.0, 1.0]]);
    let apex = 0.5;
    let got = |tol| certify_image(&trim, &plane, 0.0, 1.0, ImageBound::Radius(tol));
    assert_eq!(got(apex), Err(ImageRefusal::TooManyPieces));
    assert_eq!(got(apex * 0.99), Ok(()));
    assert_eq!(got(apex * 0.5), Ok(()));
    assert!(matches!(
        got(apex * 1.01),
        Err(ImageRefusal::TooManyPieces | ImageRefusal::NotCleared { .. })
    ));
}

/// The speed of a straight trim across the 600 x 3 patch, 0.6 of its u range at a constant
/// rate, is 360 in its parameter: it clears 300 and does not clear 400.
#[test]
fn a_trim_on_a_plane_clears_the_speed_of_its_image() {
    let s = patch(600.0, 3.0);
    let trim = bezier(&[[0.1, 0.5], [0.7, 0.5]]);
    let speed = |tol| certify_image(&trim, &s, 0.0, 1.0, ImageBound::Speed(tol)).is_ok();
    assert!(speed(300.0));
    assert!(!speed(400.0));
}

/// Near a pole: a straight trim along u at fixed v on a r 6 sphere is an arc of a circle of
/// latitude, whose radius is its distance from the axis. The bound clears half that radius
/// over the whole trim and does not clear twice it.
#[test]
fn a_trim_near_a_sphere_pole_clears_the_radius_of_its_image() {
    let (surface, _) = sphere();
    for v in [1e-6, 0.5, 1.0 - 1e-6] {
        let trim = bezier(&[[0.1, v], [0.7, v]]);
        let p = surface.point(Point2::new(0.4, v));
        let r = (p.x * p.x + p.y * p.y).sqrt();
        assert!(radius(&trim, &surface, 0.0, 1.0, 0.5 * r), "v {v}: {r}");
        assert!(!radius(&trim, &surface, 0.0, 1.0, 2.0 * r), "v {v}: {r}");
    }
}

/// The pin's trims on the boundary of the sphere's domain: a cubic run 3 % of the way down a
/// meridian from either pole (v from an end of its range), at u 0, 0.7 and 1 (either side of
/// the seam), and one along the seam at u 0 and 1, clear of the poles. Each is an arc of a
/// great circle of the r 6 ball, which clears the radius 3 and not 12. The end on the top of
/// the v range is enclosed through the span's control points.
#[test]
fn a_trim_on_the_boundary_of_a_sphere_s_domain_clears_the_radius_of_its_image() {
    let (surface, _) = sphere();
    let meridian = |u: f64, from: f64, to: f64| {
        let at = |f: f64| [u, from + f * (to - from)];
        bezier(&[at(0.0), at(1.0 / 3.0), at(2.0 / 3.0), at(1.0)])
    };
    let mut trims = Vec::new();
    for u in [0.0, 0.7, 1.0] {
        trims.push((
            meridian(u, 1.0, 0.97),
            format!("from the top pole at u {u}"),
        ));
        trims.push((
            meridian(u, 0.0, 0.03),
            format!("from the bottom pole at u {u}"),
        ));
    }
    for u in [0.0, 1.0] {
        trims.push((meridian(u, 0.2, 0.7), format!("along the seam at u {u}")));
    }
    for (trim, what) in &trims {
        assert!(radius(trim, &surface, 0.0, 1.0, 3.0), "{what}");
        assert!(!radius(trim, &surface, 0.0, 1.0, 12.0), "{what}");
    }
}

/// A C0 corner at a double knot is refused for the knot; the same double knot on a straight
/// run (a G1 join) is decided by the bound; a near-G1 corner of 1e-8 rad is still a corner,
/// but a corner changes no speed.
#[test]
fn a_c0_corner_at_a_knot_is_not_cleared() {
    let (surface, s) = sphere();
    let knots = [0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
    let ll = |lon, lat| lon_lat(&s, lon, lat);
    let corner = quadratic(
        &[
            ll(1.0, 0.3),
            ll(1.2, 0.3),
            ll(1.4, 0.3),
            ll(1.4, 0.1),
            ll(1.4, -0.1),
        ],
        &knots,
    );
    assert_eq!(
        certify_image(&corner, &surface, 0.0, 1.0, ImageBound::Radius(1e-3)),
        Err(ImageRefusal::CornerKnot { at: 0.5 })
    );
    let unit = patch(1.0, 1.0);
    let straight = quadratic(
        &[[0.2, 0.2], [0.3, 0.2], [0.4, 0.2], [0.5, 0.2], [0.6, 0.2]],
        &knots,
    );
    assert!(radius(&straight, &unit, 0.0, 1.0, 1e-3));
    let bend: f64 = 1e-8;
    let kinked = quadratic(
        &[
            [0.2, 0.2],
            [0.3, 0.2],
            [0.4, 0.2],
            [0.4 + 0.1 * cos(bend), 0.2 + 0.1 * sin(bend)],
            [0.4 + 0.2 * cos(bend), 0.2 + 0.2 * sin(bend)],
        ],
        &knots,
    );
    assert!(matches!(
        certify_image(&kinked, &unit, 0.0, 1.0, ImageBound::Radius(1e-3)),
        Err(ImageRefusal::CornerKnot { .. })
    ));
    assert!(certify_image(&kinked, &unit, 0.0, 1.0, ImageBound::Speed(0.1)).is_ok());
}

/// The pin's turn onto a latitude circle 0.01 rad from the pole, sharp in (u, v) but with a
/// least radius of about 6.8e-3 on the ball, then a corner back down a meridian whose radius
/// on the ball is about 5e-6 at t = 0.97: over `[0.9, 0.95]` the bound clears 1e-3, over
/// `[0.9, 1]`, which holds the corner, it does not.
#[test]
fn a_kink_on_the_ball_off_a_turns_parameter_is_not_cleared() {
    let (surface, s) = sphere();
    let top = 0.5 * PI - 0.01;
    let ll = |lon, lat| lon_lat(&s, lon, lat);
    let trim = quadratic(
        &[
            ll(0.0, 0.0),
            ll(0.0, top - 0.04),
            ll(0.0, top),
            ll(2.0, top),
            ll(2.06, top),
            ll(2.06, top - 0.3),
        ],
        &[0.0, 0.0, 0.0, 0.9, 0.95, 0.97, 1.0, 1.0, 1.0],
    );
    assert!(radius(&trim, &surface, 0.9, 0.95, 1e-3));
    assert!(!radius(&trim, &surface, 0.9, 1.0, 1e-3));
}

/// The typed refusals of the input.
#[test]
fn rational_trims_and_bad_input_are_refused() {
    let s = patch(1.0, 1.0);
    let line = bezier(&[[0.1, 0.1], [0.9, 0.9]]);
    let tol = ImageBound::Radius(1.0);
    assert!(matches!(
        certify_image(&line, &s, 1.0, 0.0, tol),
        Err(ImageRefusal::BadInput { .. })
    ));
    assert!(matches!(
        certify_image(&line, &s, 0.0, f64::NAN, tol),
        Err(ImageRefusal::BadInput { .. })
    ));
    let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let rational = NurbsCurve::new(
        k,
        vec![[0.1, 0.1], [0.5, 0.9], [0.9, 0.1]],
        Some(vec![1.0, 0.5, 1.0]),
    )
    .unwrap();
    assert_eq!(
        certify_image(&rational, &s, 0.0, 1.0, tol),
        Err(ImageRefusal::RationalTrim)
    );
}

/// The pin's trim into the top pole beside the seam: from the domain's corner, `λ = λ0 - α φ`
/// for the colatitude `φ` (`α` 1 over 3 % of the meridian, `α` 600 over 1e-5 of it), whose
/// image's least radius, at the pole, is `R / sqrt(1 + 4 α²)` on the r 6 ball. The bound
/// clears half that radius over the whole trim and does not clear twice it.
#[test]
fn a_trim_into_a_sphere_pole_beside_the_seam_clears_the_radius_of_its_image() {
    let (surface, s) = sphere();
    assert_eq!(lon_lat(&s, 2.0 * PI, 0.5 * PI), [1.0, 1.0]);
    for (alpha, b) in [(1.0, 0.03), (600.0, 1e-5)] {
        let at = |t: f64| {
            let phi = b * PI * t;
            lon_lat(&s, 2.0 * PI - alpha * phi, 0.5 * PI - phi)
        };
        let trim = bezier(&[at(0.0), at(1.0 / 3.0), at(2.0 / 3.0), at(1.0)]);
        let r = 6.0 / (1.0 + 4.0 * alpha * alpha).sqrt();
        assert!(radius(&trim, &surface, 0.0, 1.0, 0.5 * r), "α {alpha}: {r}");
        assert!(
            !radius(&trim, &surface, 0.0, 1.0, 2.0 * r),
            "α {alpha}: {r}"
        );
    }
}

/// A real cusp 1.5 % of the way from the sphere's pole, where the surface is regular: the
/// quadratic `(-e, h) (0, -h) (e, h)` about its apex (`e` 1e-5, `h` 2e-3 of the domain) has
/// radius `e² / 2h` in (u, v) and one about as small on the ball, and the bound does not
/// clear 1e-4 (the pin's test 13 reports it; see the check's trims tests).
#[test]
fn a_cusp_near_a_sphere_pole_is_not_cleared() {
    let (surface, _) = sphere();
    let (u, v, e, h) = (0.5, 1.0 - 0.015, 1e-5, 2e-3);
    let cusp = bezier(&[[u - e, v + h], [u, v - h], [u + e, v + h]]);
    assert!(!radius(&cusp, &surface, 0.0, 1.0, 1e-4));
}

/// A straight run of two quadratic pieces joined at a double knot, each control point
/// rounded on its own, so that the knot's two legs are parallel only to the rounding: the
/// enclosures' widths admit the knot, and the run clears 1e-3 in five directions.
#[test]
fn a_straight_run_with_rounded_control_points_clears() {
    let unit = patch(1.0, 1.0);
    let h = 1e-4;
    for a in [0.3f64, 0.7, 1.1, 2.0, 2.9] {
        let (sn, cs) = (sin(a), cos(a));
        let at = |i: f64| [0.7 + i * h * cs, 0.4 + i * h * sn];
        let run = quadratic(
            &[at(0.0), at(1.0), at(2.0), at(3.0), at(4.0)],
            &[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
        );
        assert!(radius(&run, &unit, 0.0, 1.0, 1e-3), "{a}");
    }
}

/// The pin's cubic whose first span (0 to 1e-4) collapses to within two ulps of (0.2, 0.2)
/// and which turns back sharply but smoothly inside the span 2e-3 to 3e-3 (radius about
/// 8e-9 near 3.0e-3): over that span the bound does not clear 1e-6. (The pin's stretch half
/// of the test, the sliver at the zero-speed start, waits on `PF550`.)
#[test]
fn a_turn_past_a_collapsed_end_span_is_not_cleared() {
    let unit = patch(1.0, 1.0);
    let a1 = f64::from_bits(0.2_f64.to_bits() + 1);
    let a2 = f64::from_bits(0.2_f64.to_bits() + 2);
    let trim = NurbsCurve::new(
        KnotVector::new(
            3,
            vec![
                0.0, 0.0, 0.0, 0.0, 1e-4, 1e-3, 2e-3, 3e-3, 1.0, 1.0, 1.0, 1.0,
            ],
        )
        .unwrap(),
        vec![
            [0.2, 0.2],
            [0.2, 0.2],
            [a1, 0.2],
            [a2, 0.2],
            [0.6, 0.2],
            [0.6, 0.201],
            [0.2, 0.202],
            [0.2, 0.6],
        ],
        None,
    )
    .unwrap();
    assert!(!radius(&trim, &unit, 2e-3, 3e-3, 1e-6));
}

/// The unit square as a bilinear patch, and a cubic trim through `pts` on `[lo, lo + 1]`.
fn cubic_on(pts: &[[f64; 2]; 4], lo: f64) -> NurbsCurve<2> {
    let knots = vec![lo, lo, lo, lo, lo + 1.0, lo + 1.0, lo + 1.0, lo + 1.0];
    NurbsCurve::new(KnotVector::new(3, knots).unwrap(), pts.to_vec(), None).unwrap()
}

/// The pin's cubic with `P0 = P1`: a genuine zero-speed start, its radius on the plane on
/// the growth line `4.8 |t|` to first order (`12 |a|^3 / |a x b|`, `a = P2 - P0`,
/// `b = P3 - 3 P2 + 2 P0`), so its WR-668 stretch for the tolerance `tol` is `tol / 4.8`.
const ZERO_SPEED: [[f64; 2]; 4] = [[0.2, 0.2], [0.2, 0.2], [0.6, 0.2], [0.6, 0.6]];

/// The pin's zero-speed stretch certificate over a stretch taken as the whole trim: a
/// latitude arc halfway up the r 6 ball clears half the growth line of the tolerance 1e-3,
/// from either end, and the V cusp near the pole of [`a_cusp_near_a_sphere_pole_is_not_cleared`]
/// does not.
#[test]
fn a_corner_inside_a_zero_speed_stretch_is_not_cleared() {
    let (surface, _) = sphere();
    let arc = bezier(&[[0.1, 0.5], [0.7, 0.5]]);
    for end in [0, 1] {
        assert_eq!(
            certify_stretch(&arc, &surface, end, 1.0, 1e-3),
            Ok(()),
            "{end}"
        );
    }
    let (u, v, e, h) = (0.5, 1.0 - 0.015, 1e-5, 2e-3);
    let cusp = bezier(&[[u - e, v + h], [u, v - h], [u + e, v + h]]);
    for end in [0, 1] {
        assert!(
            certify_stretch(&cusp, &surface, end, 1.0, 1e-3).is_err(),
            "{end}"
        );
    }
}

/// The pin's genuine zero-speed end: the cubic's stretch for 1e-3 (`1e-3 / 4.8`) clears
/// down to the rounding-level sliver at the start, and the reversed cubic's at its far
/// end, on the domain [0, 1] and on [1000, 1001], a domain end far from 0 (where pieces cut
/// at `2^-52` of the stretch would round onto the end).
#[test]
fn a_genuine_zero_speed_end_clears_its_stretch() {
    let unit = patch(1.0, 1.0);
    let mut back = ZERO_SPEED;
    back.reverse();
    let tol = 1e-3;
    for (trim, end, lo) in [
        (cubic_on(&ZERO_SPEED, 0.0), 0, 0.0),
        (cubic_on(&back, 0.0), 1, 0.0),
        (cubic_on(&back, 1000.0), 1, 1000.0),
    ] {
        let got = certify_stretch(&trim, &unit, end, tol / 4.8, tol);
        assert_eq!(got, Ok(()), "end {end} on [{lo}, {}]", lo + 1.0);
    }
}

/// The pin's half-line definition reports a real defect: the zero-speed cubic read against
/// a growth line 2.5 times as steep as its own (the stretch 0.4 times its own), so that its
/// radius is 0.4 times the line, does not clear (a piece of the stretch is refused); against its
/// own line it does.
#[test]
fn a_radius_below_half_the_growth_line_is_reported() {
    let unit = patch(1.0, 1.0);
    let trim = cubic_on(&ZERO_SPEED, 0.0);
    let (tol, stretch) = (1e-3, 1e-3 / 4.8);
    assert_eq!(certify_stretch(&trim, &unit, 0, stretch, tol), Ok(()));
    let got = certify_stretch(&trim, &unit, 0, 0.4 * stretch, tol);
    // A piece that does not clear is halved until the piece budget refuses it.
    let refused = matches!(
        got,
        Err(ImageRefusal::NotCleared { .. } | ImageRefusal::TooManyPieces)
    );
    assert!(refused, "{got:?}");
}

/// The pin's knot cap: the zero-speed cubic with the knot `a`, 0.9 times its sliver, inserted
/// (Boehm: the same curve to rounding). The sliver ends at `a`, inside one span, and the
/// stretch (the plain cubic's) clears.
#[test]
fn a_zero_speed_end_with_a_knot_inside_its_sliver_clears() {
    let unit = patch(1.0, 1.0);
    let pts = ZERO_SPEED;
    let plain = cubic_on(&pts, 0.0);
    let [_, _, d2] = plain.derivs::<3>(0.0, scx_nurbs::Approach::Above).unwrap();
    let accel = (d2[0] * d2[0] + d2[1] * d2[1]).sqrt();
    let p_max = (0.6_f64 * 0.6 + 0.6 * 0.6).sqrt();
    let quarter = 0.25 * STRETCH_SLIVER_ULPS * f64::EPSILON * p_max;
    let a = 0.9 * (2.0 * quarter / accel).sqrt();
    let lerp =
        |x: [f64; 2], y: [f64; 2]| [(1.0 - a) * x[0] + a * y[0], (1.0 - a) * x[1] + a * y[1]];
    let trim = NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, a, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [0.2, 0.2],
            lerp(pts[0], pts[1]),
            lerp(pts[1], pts[2]),
            lerp(pts[2], pts[3]),
            [0.6, 0.6],
        ],
        None,
    )
    .unwrap();
    assert_eq!(certify_stretch(&trim, &unit, 0, 1e-3 / 4.8, 1e-3), Ok(()));
}

/// Where `ulp(t_end)` binds the sliver it is not at the trim's rounding: the zero-speed
/// cubic on [2^33, 2^33 + 1], where `ulp(2^33)` (1.9e-6) is far above the 2e-7 sliver of
/// [0, 1], moves about 4.3e-12 within it, above `L` (1.9e-13), and is refused.
#[test]
fn a_stretch_whose_sliver_the_ulp_binds_is_not_cleared() {
    let unit = patch(1.0, 1.0);
    let lo = 8_589_934_592.0; // 2^33
    let trim = cubic_on(&ZERO_SPEED, lo);
    assert!(matches!(
        certify_stretch(&trim, &unit, 0, 1e-3 / 4.8, 1e-3),
        Err(ImageRefusal::SliverNotWithin { .. })
    ));
}

/// The pin's sliver at a collapsed end span is one polynomial piece: on the cubic of
/// [`a_turn_past_a_collapsed_end_span_is_not_cleared`] (first span within two ulps of
/// (0.2, 0.2), a sharp turn inside 2e-3 to 3e-3), a sliver from the end's derivatives alone
/// would run past 3e-3 and cover the turn; capped at the knot 1e-4 it does not, the turn is
/// in the pieces, and the stretch 0.05 does not clear.
#[test]
fn a_stretch_past_a_collapsed_end_span_is_not_cleared() {
    let unit = patch(1.0, 1.0);
    let a1 = f64::from_bits(0.2_f64.to_bits() + 1);
    let a2 = f64::from_bits(0.2_f64.to_bits() + 2);
    let trim = NurbsCurve::new(
        KnotVector::new(
            3,
            vec![
                0.0, 0.0, 0.0, 0.0, 1e-4, 1e-3, 2e-3, 3e-3, 1.0, 1.0, 1.0, 1.0,
            ],
        )
        .unwrap(),
        vec![
            [0.2, 0.2],
            [0.2, 0.2],
            [a1, 0.2],
            [a2, 0.2],
            [0.6, 0.2],
            [0.6, 0.201],
            [0.2, 0.202],
            [0.2, 0.6],
        ],
        None,
    )
    .unwrap();
    let [_, d1, d2] = trim.derivs::<3>(0.0, scx_nurbs::Approach::Above).unwrap();
    let accel = (d2[0] * d2[0] + d2[1] * d2[1]).sqrt();
    assert!(d1 == [0.0, 0.0] && accel > 0.0, "{d1:?} {accel:e}");
    let p_max = (0.6_f64 * 0.6 + 0.201 * 0.201).sqrt();
    let quarter = 0.25 * STRETCH_SLIVER_ULPS * f64::EPSILON * p_max;
    assert!((2.0 * quarter / accel).sqrt() > 3e-3);
    let got = certify_stretch(&trim, &unit, 0, 0.05, 1e-3);
    // The sliver is certified; a piece over the turn is refused.
    let refused = matches!(
        got,
        Err(ImageRefusal::NotCleared { .. } | ImageRefusal::TooManyPieces)
    );
    assert!(refused, "{got:?}");
}

/// An end other than 0 or 1, a stretch not finite and positive, and a rational trim are
/// refused by name.
#[test]
fn bad_stretch_asks_are_refused() {
    let unit = patch(1.0, 1.0);
    let trim = cubic_on(&ZERO_SPEED, 0.0);
    for (end, stretch) in [
        (2, 1e-4),
        (0, 0.0),
        (0, -1.0),
        (1, f64::NAN),
        (0, f64::INFINITY),
    ] {
        assert!(
            matches!(
                certify_stretch(&trim, &unit, end, stretch, 1e-3),
                Err(ImageRefusal::BadInput { .. })
            ),
            "{end} {stretch}"
        );
    }
    let rational = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![[0.2, 0.2], [0.6, 0.2]],
        Some(vec![1.0, 2.0]),
    )
    .unwrap();
    assert_eq!(
        certify_stretch(&rational, &unit, 0, 1e-4, 1e-3),
        Err(ImageRefusal::RationalTrim)
    );
}

/// Row `PF5973`: on a rod of radius 10 as a net over its turn, with its period, a circle round it
/// has the radius 10 on whatever turn its trim is written, and where it runs on over the seam: it
/// clears 9.9 and not 10.1. With no period the net ends at the turn and nothing past it clears.
#[test]
fn a_trim_past_the_turn_of_a_net_that_repeats_clears_as_on_it() {
    use scx_num::extent2d::Extent2d;
    use scx_nurbs_surface::ParamAxis;

    let turn = 20.0 * PI;
    let rod = crate::Cylinder::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward).unwrap();
    let open = rod
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, turn, 20.0).unwrap())
        .unwrap();
    let round = Surface::Nurbs(Arc::new(open.clone().with_period(ParamAxis::U).unwrap()));
    let open = Surface::Nurbs(Arc::new(open));
    for turns in [-2.0, -1.0, 0.0, 1.0, 3.0] {
        // within a turn, and over the seam at its end
        // (the last: over it by more than the knots' rounding, less than a parameter's step can part)
        for (from, to) in [(3.0, 50.0), (50.0, turn + 9.0), (50.0, turn + 1e-11)] {
            let at = |u: f64| [u + turns * turn, 7.0];
            let trim = bezier(&[at(from), at(to)]);
            let what = format!("{turns} turns, {from} to {to}");
            assert!(radius(&trim, &round, 0.0, 1.0, 9.9), "{what}");
            assert!(!radius(&trim, &round, 0.0, 1.0, 10.1), "{what}");
            let on_it = turns == 0.0 && to < turn;
            assert_eq!(radius(&trim, &open, 0.0, 1.0, 9.9), on_it, "{what}");
        }
    }
}

/// t2 1288T point 3: a trim along `u = 1/2` on a net of period 1/10 lies on the net's seam, where a
/// reader takes it to the end of the turn or to its start by a rounding: both pieces are met, and
/// the partials' bound holds the steeper one. Between seams one piece is, and within the net's own
/// domain the domain's alone.
#[test]
fn a_trim_on_a_seam_told_by_a_rounding_meets_both_sides() {
    use scx_num::interval::Ivl;
    use scx_nurbs_surface::ParamAxis;

    // a square walked in four legs, the last ten times as fast as the first
    let knots = vec![0.0, 0.0, 0.04, 0.07, 0.096, 0.1, 0.1];
    let corners = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]];
    let points = corners
        .iter()
        .flat_map(|[x, y]| [0.0, 1.0].map(|z| [*x, *y, z]));
    let net = NurbsSurface::new(
        KnotVector::new(1, knots).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(5, 2, points.collect()).unwrap(),
        None,
    )
    .unwrap()
    .with_period(ParamAxis::U)
    .unwrap();
    let spans = |lo: f64, hi: f64| {
        super::pieces_met(&net, ParamAxis::U, Ivl::new(lo, hi))
            .map(|met| met.into_iter().map(|(k, _)| k).collect::<Vec<_>>())
    };
    assert_eq!(spans(0.5, 0.5), Some(vec![4, 1]));
    assert_eq!(spans(-0.3, -0.3), Some(vec![4, 1]));
    assert_eq!(spans(0.52, 0.52), Some(vec![1]));
    assert_eq!(spans(0.0, 0.0), Some(vec![1]));
    assert_eq!(spans(1e6, 1e6), None);
    let speed = |u: f64| super::jacobian_over(&net, Ivl::from(u), Ivl::from(0.5)).unwrap();
    assert!((speed(0.52) - scx_num::fmath::hypot(25.0, 1.0)).abs() < 1e-6);
    assert!((speed(0.5) - scx_num::fmath::hypot(250.0, 1.0)).abs() < 1e-6);
}

/// Spans one and two ulps long round their middle onto a knot of the next span (PF11407): the piece is
/// read on its own side of it. The trim goes back over `[a, b]` alone, between the rounded middles of
/// either parity, and over a span long enough to have one.
#[test]
fn a_heading_is_read_on_the_pieces_own_span() {
    use crate::one_to_one::Halted;
    let e = f64::EPSILON;
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let trim = |a: f64, b: f64, c: f64, there: f64| {
        let knots = KnotVector::new(1, vec![0.0, 0.0, a, b, c, 2.0, 2.0]).unwrap();
        let points = [0.0, 0.6, there, 0.8, 1.0].map(|x| [x, 0.5]).to_vec();
        NurbsCurve::new(knots, points, None).unwrap()
    };
    let arms = [Vec3::X; 2];
    for [a, b, c] in [
        [1.0 + e, 1.0 + 2.0 * e, 1.0 + 4.0 * e],
        [1.0 + 2.0 * e, 1.0 + 3.0 * e, 1.0 + 5.0 * e],
        [1.0 + e, 1.25, 1.5],
    ] {
        for (there, held) in [(0.4, false), (0.7, true)] {
            let trim = trim(a, b, c, there);
            let ask = |budget: &mut Budget, stop: &Stop| {
                certify_heading(&trim, &plane, [a, c], arms, 0.1, budget, stop)
            };
            let mut budget = Budget::unlimited();
            let got = ask(&mut budget, &Stop::new()).unwrap();
            assert_eq!(got.is_ok(), held, "{a} {b} {c} {there}: {got:?}");
            // one unit short is a cut-off, not an answer
            let used = budget.used();
            assert_eq!(ask(&mut Budget::new(used), &Stop::new()), Ok(got));
            let short = ask(&mut Budget::new(used - 1), &Stop::new());
            assert!(matches!(short, Err(Halted::Exhausted(_))), "{short:?}");
            let stop = Stop::new();
            stop.set();
            let stopped = ask(&mut Budget::unlimited(), &stop);
            assert_eq!(stopped, Err(Halted::Stopped));
        }
    }
}

/// The cap counts the pieces that wait too: where none clears, half of them are enclosed when their
/// halves would be more than it.
#[test]
fn pieces_that_wait_count_towards_the_cap() {
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let trim = bezier(&[[0.0, 0.0], [1.0, 0.0]]);
    let mut budget = Budget::unlimited();
    // against the way it runs
    let arms = [-Vec3::X; 2];
    let got = certify_heading(
        &trim,
        &plane,
        [0.0, 1.0],
        arms,
        0.1,
        &mut budget,
        &Stop::new(),
    );
    assert_eq!(got, Ok(Err(ImageRefusal::TooManyPieces)));
    let points = 2;
    assert_eq!(budget.used(), points + HEADING_PIECES as u64 / 2);
}
