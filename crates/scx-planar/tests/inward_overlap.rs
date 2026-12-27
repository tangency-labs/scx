// Written for solidcorex. Apache-2.0.
//! [`reach_lower`] and [`regions_overlap`] (LP3-C, LP3-D, #25657) against closed forms: the
//! least `(p - at) . d` over known polygons, a disc, an ellipse and a cubic's hull, and the
//! area-sharing test on overlapping, nested, touching and apart regions. The pin's
//! `regions_overlap_only_where_they_share_area` cases are ported as the overlap cases.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_planar::{
    ReachError, Region, RegionBooleanError, Segment, reach_lower, reach_lower_along,
    regions_overlap,
};

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-7)).unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn poly(pts: &[Point2]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| Segment::line(pts[i], pts[(i + 1) % pts.len()]))
        .collect()
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, res()).unwrap()
}

fn rect(a: Point2, b: Point2) -> Region {
    region(poly(&[a, p(b.x, a.y), b, p(a.x, b.y)]), vec![])
}

fn disc(c: Point2, r: f64) -> Region {
    region(vec![Segment::circle(c, r, Sense::Forward)], vec![])
}

#[track_caller]
fn below(got: f64, exact: f64) {
    assert!(got <= exact, "{got} is above the exact {exact}");
    assert!(
        exact - got <= 1e-12 * exact.abs().max(1.0),
        "{got} far below {exact}"
    );
}

/// A 4 by 2 rectangle from (1, 1): along +x from (3, 2) the least is 1 - 3 = -2; along the
/// diagonal (1, 1) from (5, 5), the corner (1, 1) gives -8; from (0, 2) along +x every point
/// is ahead, and the bound is the near side's 1 (the pin's `region_reach_lower` is not capped
/// at 0: its caller caps it).
#[test]
fn a_rectangle_s_bound_is_its_nearest_corner() {
    let r = rect(p(1.0, 1.0), p(5.0, 3.0));
    below(
        reach_lower(&r, p(3.0, 2.0), Vec2::new(1.0, 0.0)).unwrap(),
        -2.0,
    );
    below(
        reach_lower(&r, p(5.0, 5.0), Vec2::new(1.0, 1.0)).unwrap(),
        -8.0,
    );
    below(
        reach_lower(&r, p(0.0, 2.0), Vec2::new(1.0, 0.0)).unwrap(),
        1.0,
    );
}

/// A triangle (0, 0), (6, 0), (0, 3): along (-1, -2) from the origin both (6, 0) and (0, 3)
/// give the least, -6.
#[test]
fn a_triangle_s_bound_is_its_extreme_vertex() {
    let r = region(poly(&[p(0.0, 0.0), p(6.0, 0.0), p(0.0, 3.0)]), vec![]);
    below(
        reach_lower(&r, p(0.0, 0.0), Vec2::new(-1.0, -2.0)).unwrap(),
        -6.0,
    );
}

/// A disc of radius 2 about (3, 4): along a unit direction from its centre the least is -2;
/// along a direction of length 5 it is -10.
#[test]
fn a_disc_s_bound_is_its_radius() {
    let r = disc(p(3.0, 4.0), 2.0);
    below(
        reach_lower(&r, p(3.0, 4.0), Vec2::new(0.6, 0.8)).unwrap(),
        -2.0,
    );
    below(
        reach_lower(&r, p(3.0, 4.0), Vec2::new(3.0, 4.0)).unwrap(),
        -10.0,
    );
}

/// A half disc (an arc and its chord): the arc is bounded by its whole circle, so along
/// -y from the centre the bound is -r though the half disc lies above y = 0: proved, not
/// tight (the pin's bound, kept).
#[test]
fn an_arc_is_bounded_by_its_circle() {
    let r = region(
        vec![
            Segment::arc(p(0.0, 0.0), p(1.0, 0.0), p(-1.0, 0.0), Sense::Forward),
            Segment::line(p(-1.0, 0.0), p(1.0, 0.0)),
        ],
        vec![],
    );
    below(
        reach_lower(&r, p(0.0, 0.0), Vec2::new(0.0, 1.0)).unwrap(),
        -1.0,
    );
    let down = reach_lower(&r, p(0.0, 0.0), Vec2::new(0.0, -1.0)).unwrap();
    below(down, -1.0);
}

/// An ellipse of semi-axes 3 (along (1, 1)/sqrt 2) and 1, as two arcs: along d its least is
/// `-sqrt((A . d)^2 + (B . d)^2)`; along x that is -sqrt(4.5 + 0.5) = -sqrt 5.
#[test]
fn an_ellipse_s_bound_is_its_support() {
    let h = 3.0 / 2f64.sqrt();
    let major = Vec2::new(h, h);
    let ratio = 1.0 / 3.0;
    let a = p(h, h);
    let b = p(-h, -h);
    let r = region(
        vec![
            Segment::ellipse(p(0.0, 0.0), major, ratio, [a, b], Sense::Forward),
            Segment::ellipse(p(0.0, 0.0), major, ratio, [b, a], Sense::Forward),
        ],
        vec![],
    );
    below(
        reach_lower(&r, p(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
        -(5f64.sqrt()),
    );
}

/// A cubic's controls bound it: a loop of a line and a cubic bulging to y = -0.75 (controls
/// at y = -1), bounded along +y by -1.
#[test]
fn a_cubic_is_bounded_by_its_controls() {
    let r = region(
        vec![
            Segment::cubic(p(0.0, 0.0), p(1.0, -1.0), p(2.0, -1.0), p(3.0, 0.0)),
            Segment::line(p(3.0, 0.0), p(0.0, 0.0)),
        ],
        vec![],
    );
    let got = reach_lower(&r, p(0.0, 0.0), Vec2::new(0.0, 1.0)).unwrap();
    below(got, -1.0);
}

/// The holes do not count: the outline is the outer loop.
#[test]
fn holes_are_inside_the_outline() {
    let hole: Vec<Segment> = vec![Segment::circle(p(0.0, 0.0), 1.0, Sense::Reversed)];
    let r = region(
        poly(&[p(-2.0, -2.0), p(2.0, -2.0), p(2.0, 2.0), p(-2.0, 2.0)]),
        vec![hole],
    );
    below(
        reach_lower(&r, p(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
        -2.0,
    );
}

/// Along `(x . radial, y . radial)` for a frame turned in 3-D: x = (0, 1, 0), y = (0, 0, 1),
/// radial = (5, 1, 0) reads as (1, 0).
#[test]
fn along_a_radial_in_three_d() {
    let r = rect(p(1.0, 1.0), p(5.0, 3.0));
    let got = reach_lower_along(
        &r,
        p(3.0, 2.0),
        [Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0)],
        Vec3::new(5.0, 1.0, 0.0),
    )
    .unwrap();
    below(got, -2.0);
}

/// A disc of radius 1 about (5, 0) seen from the origin: along +x it reaches from 4, along
/// (0.6, 0.8) from 3 - 1 = 2, and along a direction of length 2 the bound doubles; the
/// supporting circle's bound turns with the direction and never grows past the disc.
#[test]
fn a_region_ahead_reaches_from_its_near_side() {
    let r = disc(p(5.0, 0.0), 1.0);
    below(
        reach_lower(&r, p(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap(),
        4.0,
    );
    below(
        reach_lower(&r, p(0.0, 0.0), Vec2::new(0.6, 0.8)).unwrap(),
        2.0,
    );
    below(
        reach_lower(&r, p(0.0, 0.0), Vec2::new(2.0, 0.0)).unwrap(),
        8.0,
    );
    // Seen in a plane whose x axis is world z: onto (0, 0, 1) reads as (1, 0).
    let got = reach_lower_along(
        &r,
        p(0.0, 0.0),
        [Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)],
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    below(got, 4.0);
}

#[test]
fn not_finite_is_refused() {
    let r = rect(p(0.0, 0.0), p(1.0, 1.0));
    assert_eq!(
        reach_lower(&r, p(f64::NAN, 0.0), Vec2::new(1.0, 0.0)),
        Err(ReachError::NotFinite)
    );
    assert_eq!(
        reach_lower(&r, p(0.0, 0.0), Vec2::new(f64::INFINITY, 0.0)),
        Err(ReachError::NotFinite)
    );
    assert_eq!(
        reach_lower(&r, p(0.0, 0.0), Vec2::new(1e308, 1e308)),
        Err(ReachError::NotFinite)
    );
}

fn overlap(a: &Region, b: &Region) -> Result<bool, RegionBooleanError> {
    regions_overlap(a, b, res(), &mut Budget::unlimited(), &Stop::new())
}

/// The pin's `regions_overlap_only_where_they_share_area`: crossing, nested either way and
/// equal regions share area; side by side, corner to corner and apart they do not; a
/// region in another's hole does not; a disc over a square's corner does.
#[test]
fn regions_overlap_only_where_they_share_area() {
    let sq = rect(p(0.0, 0.0), p(4.0, 4.0));
    let wide = rect(p(-1.0, 1.0), p(5.0, 3.0));
    let inner = rect(p(1.0, 1.0), p(3.0, 3.0));
    assert_eq!(overlap(&sq, &wide), Ok(true));
    assert_eq!(overlap(&sq, &inner), Ok(true));
    assert_eq!(overlap(&inner, &sq), Ok(true));
    assert_eq!(overlap(&sq, &sq.clone()), Ok(true));
    assert_eq!(overlap(&sq, &rect(p(4.0, 0.0), p(8.0, 4.0))), Ok(false));
    assert_eq!(overlap(&sq, &rect(p(4.0, 4.0), p(6.0, 6.0))), Ok(false));
    assert_eq!(overlap(&sq, &rect(p(10.0, 10.0), p(12.0, 12.0))), Ok(false));
    let framed = region(
        poly(&[p(0.0, 0.0), p(4.0, 0.0), p(4.0, 4.0), p(0.0, 4.0)]),
        vec![poly(&[p(0.5, 0.5), p(0.5, 3.5), p(3.5, 3.5), p(3.5, 0.5)])],
    );
    assert_eq!(overlap(&framed, &inner), Ok(false));
    assert_eq!(overlap(&sq, &disc(p(4.0, 4.0), 1.0)), Ok(true));
    // thinner than any band: two slivers 1e-6 wide, one on the other, still share area
    let thin = rect(p(0.0, 0.0), p(1.0, 1e-6));
    assert_eq!(overlap(&thin, &thin.clone()), Ok(true));
}

#[test]
fn an_ellipse_is_read_off_chords() {
    let major = Vec2::new(2.0, 0.0);
    let e = region(
        vec![
            Segment::ellipse(
                p(0.0, 0.0),
                major,
                0.5,
                [p(2.0, 0.0), p(-2.0, 0.0)],
                Sense::Forward,
            ),
            Segment::ellipse(
                p(0.0, 0.0),
                major,
                0.5,
                [p(-2.0, 0.0), p(2.0, 0.0)],
                Sense::Forward,
            ),
        ],
        vec![],
    );
    // no longer refused (PF1037): the ellipse's chords decide the overlap
    assert_eq!(overlap(&e, &rect(p(0.0, 0.0), p(1.0, 1.0))), Ok(true));
    assert_eq!(overlap(&e, &rect(p(5.0, 5.0), p(6.0, 6.0))), Ok(false));
}

/// The pin's `regions_overlap_decides_pieces_inside_the_box_of_a_slanted_edge`: past, under
/// and across the slant `x + y = 4` of a right triangle, and the triangle drawn 1 and 4 up its
/// upright leg (sharing area, then a corner only).
#[test]
fn regions_overlap_decides_pieces_inside_the_box_of_a_slanted_edge() {
    let tri = |at: f64| region(poly(&[p(0.0, at), p(4.0, at), p(0.0, at + 4.0)]), vec![]);
    let beyond = rect(p(2.5, 2.5), p(3.5, 3.5));
    let under = rect(p(0.5, 0.5), p(1.5, 1.5));
    let across = rect(p(1.5, 1.5), p(2.5, 2.5));
    assert_eq!(overlap(&tri(0.0), &beyond), Ok(false));
    assert_eq!(overlap(&beyond, &tri(0.0)), Ok(false));
    assert_eq!(overlap(&tri(0.0), &under), Ok(true));
    assert_eq!(overlap(&under, &tri(0.0)), Ok(true));
    assert_eq!(overlap(&tri(0.0), &across), Ok(true));
    assert_eq!(overlap(&tri(0.0), &tri(1.0)), Ok(true));
    assert_eq!(overlap(&tri(0.0), &tri(4.0)), Ok(false));
}

/// The pin's `regions_overlap_caps_a_long_near_parallel_gap`: two 128 mm edges 0.75e-6 apart.
/// The pin stops at its piece cap and answers undecided; the certified intersect decides it:
/// no shared area.
#[test]
fn regions_overlap_decides_a_long_near_parallel_gap() {
    let low = rect(p(0.0, 0.0), p(128.0, 1.0));
    let high = rect(p(0.0, 1.0 + 0.75e-6), p(128.0, 2.0));
    assert_eq!(overlap(&low, &high), Ok(false));
}

/// The pin's `regions_overlap_thin_regions_touching_along_an_edge_share_no_area`: two slivers
/// 0.25e-6 thick stacked on a shared edge share no area; a square shares area with itself.
#[test]
fn regions_overlap_thin_regions_touching_along_an_edge_share_no_area() {
    let low = rect(p(0.0, 0.0), p(2.0, 0.25e-6));
    let high = rect(p(0.0, 0.25e-6), p(2.0, 0.5e-6));
    assert_eq!(overlap(&low, &high), Ok(false));
    let sq = rect(p(0.0, 0.0), p(2.0, 2.0));
    assert_eq!(overlap(&sq, &sq.clone()), Ok(true));
}

// ---- TG15: a seeded sweep against the sampled least and the closed forms ----------------

/// The least `(p - at) . d` over `region`'s outer loop sampled 400 times along each piece,
/// and 0, the bound's cap.
fn sampled_least(region: &Region, at: Point2, d: Vec2) -> f64 {
    let mut least = f64::INFINITY;
    for seg in region.outer().segments() {
        for i in 0..=400 {
            let q = seg.point_at(f64::from(i) / 400.0);
            least = least.min((q.x - at.x) * d.x + (q.y - at.y) * d.y);
        }
    }
    least
}

/// TG15 (LP3-D, `reach_lower`): over seeded random regions (a convex polygon, a whole
/// circle, a whole ellipse of two arcs, an arc closed by its chord, a cubic closed by a line,
/// at every scale from 1e-2 to 1e3), from random points along random directions of random
/// length: the bound never exceeds the sampled least `(p - at) . d` (it is proved, so no
/// sample may lie below it; uncapped, as the pin's `region_reach_lower`), and for the polygon, the circle and the ellipse,
/// where it is exact, lies within a few ulps (16, of the products' magnitude) below the
/// closed form: the least vertex, `c . d - r |d|`, `c . d - sqrt((A . d)^2 + (B . d)^2)`.
#[test]
fn the_bound_is_sound_over_random_regions_and_exact_where_it_is_a_closed_form() {
    use scx_base::hash::Rng;
    use scx_num::fmath;
    let mut rng = Rng::new(0x1AAA_BD50);
    let mut u = |lo: f64, hi: f64| lo + (hi - lo) * rng.next_f64();
    let mut exact_cases = 0;
    for trial in 0..400 {
        let scale = fmath::powi(10.0, u(-2.0, 3.0).floor() as i32);
        let c = p(u(-5.0, 5.0) * scale, u(-5.0, 5.0) * scale);
        let at = p(u(-8.0, 8.0) * scale, u(-8.0, 8.0) * scale);
        let ang = u(0.0, core::f64::consts::TAU);
        let d = Vec2::new(u(0.1, 4.0) * fmath::cos(ang), u(0.1, 4.0) * fmath::sin(ang));
        let dot = |q: Point2| (q.x - at.x) * d.x + (q.y - at.y) * d.y;
        let norm = fmath::hypot(d.x, d.y);
        // the region, and its exact least where the bound is one
        let (region, exact) = match trial % 5 {
            0 => {
                // a convex polygon: angles sorted around `c`, radii within a factor of 2 of
                // each other (convex enough to be simple: a star-shaped loop is)
                let n = 3 + (trial / 5) % 5;
                let pts: Vec<Point2> = (0..n)
                    .map(|i| {
                        let a =
                            core::f64::consts::TAU * (f64::from(i) + u(0.1, 0.9)) / f64::from(n);
                        let r = u(1.0, 2.0) * scale;
                        p(c.x + r * fmath::cos(a), c.y + r * fmath::sin(a))
                    })
                    .collect();
                let least = pts.iter().map(|&q| dot(q)).fold(f64::INFINITY, f64::min);
                (region(poly(&pts), vec![]), Some(least))
            }
            1 => {
                let r = u(0.5, 3.0) * scale;
                (disc(c, r), Some(dot(c) - r * norm))
            }
            2 => {
                let m = u(1.0, 3.0) * scale;
                let a = u(0.0, core::f64::consts::TAU);
                let major = Vec2::new(m * fmath::cos(a), m * fmath::sin(a));
                let ratio = u(0.1, 0.9);
                let (e1, e2) = (
                    p(c.x + major.x, c.y + major.y),
                    p(c.x - major.x, c.y - major.y),
                );
                let b = Vec2::new(-major.y, major.x) * ratio;
                let reach = fmath::hypot(major.x * d.x + major.y * d.y, b.x * d.x + b.y * d.y);
                (
                    region(
                        vec![
                            Segment::ellipse(c, major, ratio, [e1, e2], Sense::Forward),
                            Segment::ellipse(c, major, ratio, [e2, e1], Sense::Forward),
                        ],
                        vec![],
                    ),
                    Some(dot(c) - reach),
                )
            }
            3 => {
                // an arc of a circle of radius r from angle a0 sweeping `sweep`, closed by
                // its chord
                let r = u(0.5, 3.0) * scale;
                let (a0, sweep) = (u(0.0, 6.0), u(0.3, 4.5));
                let at_angle = |t: f64| p(c.x + r * fmath::cos(t), c.y + r * fmath::sin(t));
                let (s, e) = (at_angle(a0), at_angle(a0 + sweep));
                (
                    region(
                        vec![Segment::arc(c, s, e, Sense::Forward), Segment::line(e, s)],
                        vec![],
                    ),
                    None,
                )
            }
            _ => {
                // a cubic bulging below its base line, closed by the line back
                let len = u(1.0, 4.0) * scale;
                let (x1, x2) = (u(0.0, 0.5) * len, u(0.5, 1.0) * len);
                let (y1, y2) = (-u(0.1, 3.0) * scale, -u(0.1, 3.0) * scale);
                let q = |x: f64, y: f64| p(c.x + x, c.y + y);
                (
                    region(
                        vec![
                            Segment::cubic(q(0.0, 0.0), q(x1, y1), q(x2, y2), q(len, 0.0)),
                            Segment::line(q(len, 0.0), q(0.0, 0.0)),
                        ],
                        vec![],
                    ),
                    None,
                )
            }
        };
        let got = reach_lower(&region, at, d).unwrap();
        let sampled = sampled_least(&region, at, d);
        assert!(
            got <= sampled,
            "trial {trial}: {got} is above the sampled least {sampled}"
        );
        if let Some(exact) = exact {
            let magnitude = dot(c).abs() + norm * 4.0 * scale + exact.abs();
            assert!(
                got <= exact,
                "trial {trial}: {got} is above the exact {exact}"
            );
            assert!(
                exact - got <= 16.0 * f64::EPSILON * magnitude,
                "trial {trial}: {got} far below the exact {exact}"
            );
            exact_cases += 1;
        }
    }
    assert_eq!(exact_cases, 240);
}
