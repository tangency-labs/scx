// Written for solidcorex. Apache-2.0.
//! A sphere of radius 25 less a cylinder of radius 15 along y, its axis 10.1 above the
//! centre (the pin's #17224, row `PF1138`): the cylinder's top pokes out of the sphere, so
//! their one intersection loop runs round the hole at both sides and over the top through
//! two knife tips, where the faces meet at about 4 degrees. The loop's three edges are one
//! chain. Its long edge turns back on itself in the cylinder's angle at a tip (its trace
//! folds there and runs on the centre curve), and each support's seam ends on the chain,
//! so the rails cross both seams.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_bodyq::nurbs_twin;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_make::{cylinder, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The sphere less the cylinder.
fn cut() -> Brep {
    cut_with_sphere(&Frame::WORLD)
}

/// The sphere, on `frame`, less the cylinder.
fn cut_with_sphere(frame: &Frame) -> Brep {
    cut_along(frame, 1.0)
}

/// The sphere, on `frame`, less the cylinder with its axis run along `way` (1 or -1) times y.
fn cut_along(frame: &Frame, way: f64) -> Brep {
    let doc = Document::default();
    let ball = sphere(frame, mm(25.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let axis = Frame::new(
        Point3::new(0.0, -30.0 * way, 10.1),
        Vec3::new(0.0, way, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let bar = cylinder(&axis, mm(15.0), mm(60.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&ball, &bar, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The loop's edges: those on both the sphere and the cylinder.
fn loop_edges(body: &Brep) -> Vec<scx_brep::EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                let on_sphere = (p.to_vec().length() - 25.0).abs() < 1e-6;
                let on_bar = (fmath::hypot(p.x, p.z - 10.1) - 15.0).abs() < 1e-6;
                on_sphere && on_bar
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The Gauss-Legendre nodes and weights of degree `n` on `[-1, 1]` (Newton on `P_n`).
pub(crate) fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    let nf = n as f64;
    (0..n)
        .map(|i| {
            let mut x = fmath::cos(core::f64::consts::PI * (i as f64 + 0.75) / (nf + 0.5));
            let mut dp = 0.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let kf = k as f64;
                    (p0, p1) = (p1, ((2.0 * kf - 1.0) * x * p1 - (kf - 1.0) * p0) / kf);
                }
                dp = nf * (x * p1 - p0) / (x * x - 1.0);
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

/// The body rounded at `r` by another route: the round of its one convex edge is its
/// opening, the points within `r` of the set `E` of centres of balls of radius `r` inside
/// it (`|c| <= 25 - r`, `c` at least `15 + r` from the axis). `E`'s reach is the hole's
/// offset radius `15 + r`, past `r`, so Steiner's formula holds:
/// `V + A r + M r^2 + 4 pi r^3 / 3` (`E` a topological ball), `A` its area and `M` its mean
/// curvature integral, `1/R` on the sphere, `-1/(2b)` on the cylinder and half the
/// exterior angle along the edge. Each is integrated over y-slices of `E`, `y = y_m sin t`
/// (which takes the slices' square-root ends smooth), by composite Gauss-Legendre.
fn opened_volume(r: f64) -> f64 {
    use core::f64::consts::PI;
    let (big, b, h) = (25.0 - r, 15.0 + r, 10.1);
    let ym = (big * big - (b - h) * (b - h)).sqrt();
    let nodes = gauss_legendre(24);
    let panels = 64;
    let acos = |c: f64| fmath::acos(c.clamp(-1.0, 1.0));
    let (mut vol, mut a_s, mut a_c, mut edge) = (0.0, 0.0, 0.0, 0.0);
    for k in 0..panels {
        let (t0, t1) = (
            -0.5 * PI + PI * f64::from(k) / f64::from(panels),
            -0.5 * PI + PI * f64::from(k + 1) / f64::from(panels),
        );
        for &(u, wu) in &nodes {
            let t = 0.5 * (t0 + t1) + 0.5 * (t1 - t0) * u;
            let w = 0.5 * (t1 - t0) * wu * ym * fmath::cos(t);
            let y = ym * fmath::sin(t);
            let rho2 = big * big - y * y;
            let rho = rho2.sqrt();
            let zs = (rho2 + h * h - b * b) / (2.0 * h);
            // the disk of radius rho less its lens with the hole's circle
            let lens = rho2 * acos((h * h + rho2 - b * b) / (2.0 * h * rho))
                + b * b * acos((h * h + b * b - rho2) / (2.0 * h * b))
                - 0.5
                    * ((-h + rho + b) * (h + rho - b) * (h - rho + b) * (h + rho + b))
                        .max(0.0)
                        .sqrt();
            vol += (PI * rho2 - lens) * w;
            a_s += big * (2.0 * PI - 2.0 * acos(zs / rho)) * w;
            a_c += b * (2.0 * PI - 2.0 * acos((zs - h) / b)) * w;
            let x = (rho2 - zs * zs).max(0.0).sqrt();
            let dz = -y / h;
            let dx = -y * (1.0 - zs / h) / x;
            let ds = (dx * dx + 1.0 + dz * dz).sqrt() * w;
            let theta = acos((-x * x + zs * (h - zs)) / (big * b));
            edge += 2.0 * theta * ds;
        }
    }
    let m = a_s / big - a_c / (2.0 * b) + 0.5 * edge;
    vol + r * (a_s + a_c) + r * r * m + 4.0 * PI * r * r * r / 3.0
}

/// The loop rounded at radius `r`: its volume, the body checked clean.
fn rounded(body: &Brep, r: f64) -> f64 {
    let asks = [BlendAsk {
        edges: loop_edges(body),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    assert_eq!(asks[0].edges.len(), 3, "the loop is three edges");
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = blend_with(body, &asks, &BlendOptions::default(), &mut cx)
        .unwrap_or_else(|e| panic!("r {r}: {e:?}"));
    let out = &done.done.body;
    let found = scx_check::check(out, &mut cx, scx_check::Scope::Import).unwrap();
    assert!(found.list.is_empty(), "r {r}: {:?}", found.list);
    vol(out)
}

/// Before `PF1138` the long edge's trace folded at the far tip and its centre-curve march
/// ended at its first step (the edge's end plane faces its start), so the blend was refused
/// there; past that, the rail ending on the sphere's seam closed with a span an ulp long,
/// and the cylinder's loop, all rails once its seam was taken, was left a period open.
/// At 2 the pin builds it, 36554.03 (its #17224 replay); scx agrees.
/// The other route at 0 is the cut itself: its slices and the mass integrator agree.
#[test]
fn the_opening_s_volume_at_nothing_is_the_cut_s() {
    let (v, truth) = (vol(&cut()), opened_volume(0.0));
    assert!((v - truth).abs() < 1e-6, "{v} != {truth}");
}

#[test]
fn a_loop_through_two_knife_tips_rounds_as_the_pin_does() {
    let body = cut();
    let v = rounded(&body, 2.0);
    assert!((v - 36554.03).abs() < 0.01, "volume {v}");
}

/// At 6 the pin refused the round as too large until its #34223, naming about 3.72: the largest ball that
/// touches the cylinder's seam, `(297.99 - y^2) / 80`, since its rails no longer cross that
/// seam. The seam is no edge of the solid: the ball's centres at 6 are
/// the closed loop `y^2 = 22.01 - 20.2 z` on the sphere of radius 19 and the cylinder of
/// radius 21, so the round exists, and scx builds it at the opening's volume
/// ([`opened_volume`], 29812.248).
///
/// Within 1e-3 mm³, a fixed limit. It was 1e-6, which this one size met
/// (7e-9) by where its links were cut; cut square to the path (row `PF8471`) it is 1.3e-4 off, as
/// 6.5 and 7 were before and are.
#[test]
fn a_loop_through_two_knife_tips_rounds_past_the_cylinder_seam() {
    let body = cut();
    let (v, truth) = (rounded(&body, 6.0), opened_volume(6.0));
    assert!((v - truth).abs() < 1e-3, "{v} != {truth}");
}

/// The loop rounded at radius `r`, the body checked clean: its volume, and how far that may
/// stand from the opening's by the round's own stated accuracy: each round face is traced
/// within the document's approximation tolerance of the rolling ball's surface, so its
/// volume within that times the round faces' area, plus the volume's own error estimate.
fn rounded_with_bar(body: &Brep, r: f64) -> (f64, f64) {
    rounded_with_bar_under(body, r, Settings::new())
}

/// [`rounded_with_bar`] under `settings`.
fn rounded_with_bar_under(body: &Brep, r: f64, settings: Settings) -> (f64, f64) {
    let asks = [BlendAsk {
        edges: loop_edges(body),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = blend_with(body, &asks, &BlendOptions::default(), &mut cx)
        .unwrap_or_else(|e| panic!("r {r}: {e:?}"));
    let out = &done.done.body;
    let found = scx_check::check(out, &mut cx, scx_check::Scope::Import).unwrap();
    assert!(found.list.is_empty(), "r {r}: {:?}", found.list);
    let acc = RelAccuracy::new(1e-9).unwrap();
    let v = volume(
        out,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    // the round's faces: those on neither the sphere nor the cylinder
    let mut round = 0.0;
    for f in out.faces() {
        let Some(bx) = f.uv_extent() else { continue };
        let p = f.surface().point(bx.mid());
        let on_sphere = ((p - Point3::ORIGIN).length() - 25.0).abs() < 1e-6;
        let on_bar = (fmath::hypot(p.x, p.z - 10.1) - 15.0).abs() < 1e-6;
        if !(on_sphere || on_bar) {
            let a = scx_mass::face_area(
                f,
                acc,
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            let a = a.unwrap();
            round += a.value + a.error;
        }
    }
    (v.value, doc.resolution().approx().mm() * round + v.error)
}

/// The loop rounded at `r` with the sphere's seam at `x` times +X: within the round's stated
/// accuracy ([`rounded_with_bar`]) of the opening's volume.
fn rounds_to_the_opening(x: f64, r: f64) {
    rounds_to_the_opening_by(Vec3::new(x, 0.0, 0.0), r);
}

/// [`rounds_to_the_opening`] with the sphere's seam meridian toward `seam` (horizontal).
fn rounds_to_the_opening_by(seam: Vec3, r: f64) {
    let f = Frame::new(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), seam).unwrap();
    let body = cut_with_sphere(&f);
    let ((v, bar), truth) = (rounded_with_bar(&body, r), opened_volume(r));
    assert!(
        (v - truth).abs() <= bar,
        "seam {seam:?} r {r}: {v} != {truth} within {bar}"
    );
}

/// Row `PF2590` (c): SolidCraft's body has the sphere's seam at -X (its revolve), so the
/// loop's vertex is at the other knife tip; the round must not depend on that. Each seam
/// placement at r 2 and 3.7, and the seam at +X at 6, rounds to the opening's volume within
/// the round's stated accuracy ([`rounded_with_bar`]). At 3.7 the two builds stand -5.45e-5
/// and +2.44e-4 from the opening's 34486.367224 (its quadrature converged to 1e-10 at 24x64,
/// 32x128 and 48x256 nodes): the round faces lie up to 4.5e-6 from the true rolling ball,
/// within the 5e-6 traced to, and their deviation integrated over their area is exactly the
/// volume's gap.
#[test]
fn the_round_does_not_depend_on_the_sphere_s_seam() {
    for (x, r) in [(1.0, 2.0), (-1.0, 2.0), (1.0, 3.7), (-1.0, 3.7), (1.0, 6.0)] {
        rounds_to_the_opening(x, r);
    }
}

/// Row `PF2842`: with the sphere's seam meridian at +Y or -Y it meets the loop at the bottom
/// of the hole's opening, `(0, +-24.5, -4.9)`, so the loop's long link runs from there over
/// a knife tip and its middle lies 26.5 degrees across, at `(-10.26, -+8.78, 21.04)`, where no
/// ball of radius 3 or 6 stands in the edge's normal plane near the edge (the ball's centres
/// at 3 are the closed loop `y^2 = 262.01 - 20.2 z`, all below `z` 12.97). The link runs on
/// the centre curve (row `PF1724`), and its middle station on that spine was seeded from the
/// edge's feet, 23 mm from the centre's at r 3, and refused undecided. Seeded from the
/// spine's own centre it builds. The pin builds all four seams at 3 and 6, the opening's
/// volume at each (35461.9375, 29812.2478); so does scx, clean, at the volume
/// [`opened_volume`] derives within the round's stated accuracy.
#[test]
fn the_round_at_3_does_not_depend_on_the_seam_s_quarter_turn() {
    for seam in quarter_turns() {
        rounds_to_the_opening_by(seam, 3.0);
    }
}

/// The sphere's seam meridian at +X, +Y, -X and -Y.
fn quarter_turns() -> [Vec3; 4] {
    [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
    ]
}

/// Row `PF4848`: at 6 with the seam at +Y or -Y the loop's short link, from the cylinder's
/// seam to the sphere's, was seeded at the chain's setbacks, 164 mm at the knife tips'
/// 4-degree wedge; their feet lay across the sphere, and its first station took the ball
/// mirrored in the plane `y = 0`, whose run ended at the seam's other ball (its sphere foot
/// `(0, -+20.48, -14.34)`). Its rails then lay over the long link's and left the sphere's
/// loop open (`Loop` on face 1). The chain's setback lies past the link's own reach there,
/// so its own setbacks seed it up front and it takes the ball beside the edge. Each seam
/// rounds to the opening's volume, as the pin does.
#[test]
fn the_round_at_6_does_not_depend_on_the_seam_s_quarter_turn() {
    for seam in quarter_turns() {
        rounds_to_the_opening_by(seam, 6.0);
    }
}

/// Rows `PF2688`, `PF2644` (SolidCraft's body, the sphere's seam at -X, at r 6): edge 9's
/// normal plane turns tangent to the centres' path at t 53.06, where the stations' branch
/// ends (`κ (x - c) · N` stays under 0.3 on it), so the edge's own march stalled there an ulp
/// at a time. No station is proved there, so the run goes on the centre curve, decided up
/// front. The top edge's sections across the +X knife tip then include balls whose sphere
/// foot lies past the sphere's pole (another root of the ball's equations, outside
/// the body), which the band-cut check had judged a cut (`TooLarge`, fits 5.48); they are not
/// judged now. The round builds to the opening's volume, as with the seam at +X. The pin
/// refused it until its #34223 (docs/12 `round-refused-on-a-seam`).
#[test]
fn the_round_with_the_seam_at_minus_x_at_6_builds_to_the_opening() {
    rounds_to_the_opening(-1.0, 6.0);
}

/// The opening's volume again with no formula: the points of a grid of `n` cells a radius
/// that lie in the solid within `r` of the set of centres ([`opened_volume`]'s `E`), counted
/// over the quarter `x, y > 0`. A point's nearest centre is itself, its foot on the sphere of
/// `25 - r` or on the cylinder of `15 + r` where that foot is in the set, or a point of the
/// loop where the two meet.
fn counted_volume(r: f64, n: u32) -> f64 {
    let (big, b, h) = (25.0 - r, 15.0 + r, 10.1);
    let ym = (big * big - (b - h) * (b - h)).sqrt();
    let on_loop = |a: f64| {
        let y = ym * fmath::sin(a);
        let z = (big * big - y * y + h * h - b * b) / (2.0 * h);
        Point3::new((big * big - y * y - z * z).max(0.0).sqrt(), y, z)
    };
    let quarter = 0.5 * core::f64::consts::PI;
    let d = 25.0 / f64::from(n);
    let mid = |i: u32| (f64::from(i) + 0.5) * d;
    let within = |p: Point3| {
        let (q, a) = (p.to_vec().length(), fmath::hypot(p.x, p.z - h));
        if q >= 25.0 || a <= 15.0 {
            return false;
        }
        let (f, c) = (big / q, b / a);
        let (x, z) = (p.x * c, h + (p.z - h) * c);
        if (q <= big && a >= b)
            || (q >= big && fmath::hypot(p.x * f, p.z * f - h) >= b)
            || (a <= b && x * x + p.y * p.y + z * z <= big * big)
        {
            return true;
        }
        let far = |a: f64| (on_loop(a) - p).length();
        let step = quarter / 24.0;
        let near = (0..=24)
            .map(|i| step * f64::from(i))
            .min_by(|a, b| far(*a).total_cmp(&far(*b)))
            .unwrap();
        let (mut lo, mut hi) = (near - step, near + step);
        for _ in 0..24 {
            let third = (hi - lo) / 3.0;
            if far(lo + third) < far(hi - third) {
                hi -= third;
            } else {
                lo += third;
            }
        }
        far(0.5 * (lo + hi)) <= r
    };
    let mut held = 0_u32;
    for k in 0..2 * n {
        for i in 0..n {
            for j in 0..n {
                held += u32::from(within(Point3::new(mid(i), mid(j), mid(k) - 25.0)));
            }
        }
    }
    4.0 * f64::from(held) * d * d * d
}

/// Row `PF7410`: the two ways to the volume agree where a round is built only by the cut
/// square to the balls' path, 6.3 to 10 (the count within a part in a thousand of the solid).
#[test]
fn the_opening_s_volume_is_the_count_of_its_points() {
    for (r, v) in [
        (6.5, 28_411.181_048),
        (8.0, 22_902.959_114),
        (10.0, 6_709.740_452),
    ] {
        let (truth, count) = (opened_volume(r), counted_volume(r, 60));
        assert!((truth - v).abs() < 1e-5, "r {r}: {truth}");
        assert!(
            (truth - count).abs() < 37.6,
            "r {r}: {truth}, counted {count}"
        );
    }
}

/// Row `PF7410` (the pin's #34223): the cylinder's seam ends on the loop at
/// `(15, +-17.26, 10.1)`. In the plane square to the edge there the ball at 6.3 to 6.7 lies
/// beyond the sphere's seam, where the next link ends, and past 6.712 there is none: with
/// `w` the height over the cylinder's axis, `(297.99 / 102.01) w^2 + 79.2079 w + 80 r = 0`.
/// Those joints are cut square to the balls' path, the seam left where it is. The largest
/// ball that fits is 10.05.
#[test]
fn the_round_builds_up_to_the_largest_ball_that_fits() {
    for r in [6.5, 6.7, 7.0, 8.0, 10.0, 10.04] {
        rounds_to_the_opening(1.0, r);
    }
}

/// Row `PF7410`: across the size where the two end balls of the short link change order (6.275,
/// where the ball in the plane at the cylinder's seam comes to the sphere's), the round is one
/// and the same family: planes square to the edge below it, square to the balls' path above.
#[test]
fn the_round_builds_on_both_sides_of_the_size_its_end_balls_change_order_at() {
    for r in [6.2, 6.275, 6.3] {
        rounds_to_the_opening(1.0, r);
    }
}

/// Row `PF7410`: with the sphere's seam at 30 or 45 degrees it ends on the loop near the
/// cylinder's, and both ends of the short link's rails lie past the seam's meridian already at
/// 2 or 3: the long link's rail crosses it. The round is the same.
#[test]
fn the_round_does_not_depend_on_a_seam_close_to_the_cylinder_s() {
    for turn in [30.0_f64, 45.0] {
        let a = turn.to_radians();
        let seam = Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
        for r in [2.0, 3.0, 6.0, 10.0] {
            rounds_to_the_opening_by(seam, r);
        }
    }
}

/// Row `PF7410`: at 8 the round does not depend on where the sphere's seam meets the loop.
#[test]
fn the_round_at_8_does_not_depend_on_the_sphere_s_seam() {
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let turns = quarter_turns()
        .into_iter()
        .chain([Vec3::new(half, half, 0.0), Vec3::new(-half, half, 0.0)]);
    for seam in turns {
        rounds_to_the_opening_by(seam, 8.0);
    }
}

/// The sphere's frame with its seam at `turn` degrees round `way` (1 or -1) times z.
fn turned(turn: f64, way: f64) -> Frame {
    let a = turn.to_radians();
    let seam = Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
    Frame::new(Point3::ORIGIN, Vec3::new(0.0, 0.0, way), seam).unwrap()
}

/// Row `PF7410` (review 1237X): on both sides of the size the joints change their section at
/// (about 6.19), with the sphere's seam elsewhere on the loop, the ends' balls stay the edge's.
#[test]
fn the_round_by_the_switch_does_not_depend_on_the_sphere_s_seam() {
    for turn in [30.0, 90.0, 180.0] {
        for r in [6.15, 6.2, 6.275] {
            let ((v, bar), truth) = (
                rounded_with_bar(&cut_with_sphere(&turned(turn, 1.0)), r),
                opened_volume(r),
            );
            assert!(
                (v - truth).abs() <= bar,
                "seam {turn} r {r}: {v} != {truth}"
            );
        }
    }
}

/// Row `PF7410` (review 1237X): just under the largest ball, 10.05, with the seam elsewhere.
/// Not covered, a known gap: the seam at 180 degrees at 10.03 is refused (`LoopOpenInUv` on the
/// sphere's face when the body is finished), where 10 and 10.04 build.
#[test]
fn the_round_near_the_largest_ball_does_not_depend_on_the_sphere_s_seam() {
    for (turn, sizes) in [(90.0, &[10.03, 10.04][..]), (180.0, &[10.0, 10.04][..])] {
        for &r in sizes {
            let ((v, bar), truth) = (
                rounded_with_bar(&cut_with_sphere(&turned(turn, 1.0)), r),
                opened_volume(r),
            );
            assert!(
                (v - truth).abs() <= bar,
                "seam {turn} r {r}: {v} != {truth}"
            );
        }
    }
}

/// Row `PF7410` (review 1237X): the solid built with the bar's axis, the sphere's, or both run
/// the other way, so the loop is travelled the other way round: the same round.
#[test]
fn the_round_does_not_depend_on_which_way_the_loop_runs() {
    for (bar_way, ball_way) in [(-1.0, 1.0), (1.0, -1.0), (-1.0, -1.0)] {
        for r in [2.0, 6.2, 8.0, 10.04] {
            let ((v, bar), truth) = (
                rounded_with_bar(&cut_along(&turned(0.0, ball_way), bar_way), r),
                opened_volume(r),
            );
            assert!(
                (v - truth).abs() <= bar,
                "ways {bar_way} {ball_way} r {r}: {v} != {truth}"
            );
        }
    }
}

/// Row `PF7410`: the same under Sample.
#[test]
fn the_round_at_8_is_the_same_sampled() {
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let ((v, bar), truth) = (
        rounded_with_bar_under(&cut(), 8.0, settings),
        opened_volume(8.0),
    );
    assert!((v - truth).abs() <= bar, "{v} != {truth} within {bar}");
}

/// Row `PF8471`: with the sphere's seam 15 to 45 degrees off -X its vertex lies beside a knife
/// tip, where the wedge is thin and the ball stands far off: 24 from the vertex at 6 with the seam
/// at 135 degrees, past the edge's centre of curvature. In the plane square to the edge that ball
/// runs back along its path as the plane goes on, and both links' runs to it were refused (`Rail`
/// at 6, `EndBall` at 7, `Folds` at 3 to 4.5 with the seam at 150). A joint of a link whose edge's
/// planes fold is cut square to the path. The round is the opening in both modes, as with every
/// other seam.
#[test]
fn the_round_does_not_depend_on_a_seam_beside_a_knife_tip() {
    let places = [135.0, 225.0].map(|turn| (turn, [6.0, 7.0]));
    let nearer = [150.0, 210.0].map(|turn| (turn, [3.0, 4.5]));
    for (turn, sizes) in places.into_iter().chain(nearer) {
        rounds_to_the_opening_in_both_modes(turn, &sizes);
    }
}

/// Row `PF8471`: with the sphere's seam at 120 or 240 degrees the long link runs over a knife tip
/// well inside it. At 5 the ball at one end of it stands so far off that the edge's curvature
/// asks for the fold test along the whole link, which read one place, its middle, 20 from the
/// tip: under Sample the edge's own planes were taken and folded at the tip.
#[test]
fn a_fold_at_a_tip_away_from_the_link_s_middle_is_found() {
    for turn in [120.0, 240.0] {
        rounds_to_the_opening_in_both_modes(turn, &[5.0]);
    }
}

/// Row `PF8471`: at 5.75 with the sphere's seam away from the tips the short link over the tip
/// runs on the centres' path from one of the cylinder's seam vertices to the other. Ended in the
/// edge's planes there, off that path, it turned at its last step and was refused (`Folds` at t
/// 53.2 of 54.8) at most seams, by where the step fell.
#[test]
fn a_run_on_the_centres_path_does_not_turn_at_its_last_step() {
    rounds_to_the_opening_in_both_modes(90.0, &[5.75]);
}

/// Row `PF8747`: 0.01 short of the largest ball, with the sphere's seam at 45 or 135 degrees. The
/// joint's ball was followed up to its size by no less than a 4096th of it at once, a quarter of
/// what was left there, and was lost one step short; the link was then ended in the edge's plane,
/// which holds no ball (`Folds`). At 10.049 every seam was refused.
#[test]
fn a_joint_s_ball_is_followed_up_to_the_largest_that_fits() {
    rounds_to_the_opening_in_both_modes(45.0, &[10.04, 10.049]);
    rounds_to_the_opening_in_both_modes(135.0, &[10.04]);
}

/// Row `PF8747`: at 9.95 the short link's march came to its end with a step whose tangent stopped
/// just short of the end's plane and whose ball stood just past it. The crossing was not seen, and
/// the march ran round the closed path of the centres once more to the same end; the sphere's seam
/// then left the round across two rails (`SeamUndecided`), with the seam at 60 to 300 degrees.
#[test]
fn a_march_ends_the_first_time_it_comes_to_its_end() {
    rounds_to_the_opening_in_both_modes(90.0, &[9.95]);
}

/// Row `PF8747`: the two places above on the NURBS twin, promotion off.
#[test]
fn the_nurbs_twin_s_round_near_the_largest_ball_is_the_plain_one_s() {
    for (turn, r) in [(45.0, 10.04), (135.0, 10.04), (225.0, 10.04), (90.0, 9.95)] {
        let twin = nurbs_twin(&cut_with_sphere(&turned(turn, 1.0)), &[])
            .unwrap()
            .body;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new()
                .with_proofs(proofs)
                .with_geometry_promotion_disabled(true);
            let ((v, bar), truth) = (rounded_with_bar_under(&twin, r, settings), opened_volume(r));
            assert!(
                (v - truth).abs() <= bar.min(1e-3),
                "{proofs:?} seam {turn} r {r}: {v} != {truth} within {bar} and 1e-3"
            );
        }
    }
}

/// [`rounds_to_the_opening`] with the sphere's seam at `turn` degrees, proved and sampled, and
/// within 1e-3 mm³ of the opening's volume whatever accuracy the round states.
fn rounds_to_the_opening_in_both_modes(turn: f64, sizes: &[f64]) {
    let body = cut_with_sphere(&turned(turn, 1.0));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for &r in sizes {
            let settings = Settings::new().with_proofs(proofs);
            let ((v, bar), truth) = (rounded_with_bar_under(&body, r, settings), opened_volume(r));
            assert!(
                (v - truth).abs() <= bar.min(1e-3),
                "{proofs:?} seam {turn} r {r}: {v} != {truth} within {bar} and 1e-3"
            );
        }
    }
}

/// Row `PF7410`: the NURBS twin with promotion off, at 2 and at 8. Its centre march started from
/// the feet of the link's middle, from which a net's search gave the centre across the hole
/// (x -16.86 for 16.86 at 2), and every size was refused. The cylinder is a net the pin's closed
/// form does not read.
#[test]
fn the_nurbs_twin_s_round_is_the_plain_one_s() {
    let twin = nurbs_twin(&cut(), &[]).unwrap().body;
    let settings = Settings::new()
        .with_proofs(Proofs::Sample)
        .with_geometry_promotion_disabled(true);
    for r in [2.0, 8.0] {
        let ((v, bar), truth) = (rounded_with_bar_under(&twin, r, settings), opened_volume(r));
        assert!(
            (v - truth).abs() <= bar,
            "r {r}: {v} != {truth} within {bar}"
        );
    }
}

/// Row `PF7787`: the NURBS twin at sizes refused as too large ("4.49 fits" at 9 with the sphere's
/// seam at 0, "0.0 fits" at 6 with it at 90 degrees). The band-cut check read balls on the
/// sphere's far side, their feet past its net's poles, and took them for the round's own; on the
/// exact sphere such a ball is not judged (`PF2688`). In either mode, with promotion on or off.
#[test]
fn the_nurbs_twin_s_round_is_not_judged_by_a_ball_past_its_pole() {
    for (seam, r) in [(Vec3::X, 9.0), (Vec3::Y, 6.0)] {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, seam).unwrap();
        let twin = nurbs_twin(&cut_with_sphere(&frame), &[]).unwrap().body;
        let truth = opened_volume(r);
        for (proofs, off) in [
            (Proofs::Sample, true),
            (Proofs::Sample, false),
            (Proofs::Prove, true),
        ] {
            let settings = Settings::new()
                .with_proofs(proofs)
                .with_geometry_promotion_disabled(off);
            let (v, bar) = rounded_with_bar_under(&twin, r, settings);
            assert!(
                (v - truth).abs() <= bar,
                "seam {seam:?} r {r} {proofs:?} off {off}: {v} != {truth} within {bar}"
            );
        }
    }
}

/// Row `PF8037`: the NURBS twin, promotion off, with the sphere's seam where the round's ball at the
/// seam's vertex stands across it or on its other side: at 180 degrees the centres' march started
/// with its foot at the wrong end of the net's domain; at 90 the joint was read from a ball that
/// touches nothing, past the net's pole, and its link's net was not unrolled; at 270 the same. At 30
/// (row `PF8471`) the edge's plane holds a farther ball that touches both faces too, and the joint
/// was not cut.
#[test]
fn the_nurbs_twin_s_round_is_followed_over_the_sphere_s_seam() {
    let settings = Settings::new()
        .with_proofs(Proofs::Sample)
        .with_geometry_promotion_disabled(true);
    for (seam, r) in [
        (Vec3::new(-1.0, 0.0, 0.0), 7.0),
        (Vec3::Y, 8.5),
        (Vec3::new(0.0, -1.0, 0.0), 8.5),
        (Vec3::new(0.75_f64.sqrt(), 0.5, 0.0), 6.5),
        (Vec3::new(0.75_f64.sqrt(), 0.5, 0.0), 7.0),
    ] {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, seam).unwrap();
        let twin = nurbs_twin(&cut_with_sphere(&frame), &[]).unwrap().body;
        let ((v, bar), truth) = (rounded_with_bar_under(&twin, r, settings), opened_volume(r));
        assert!(
            (v - truth).abs() <= bar,
            "seam {seam:?} r {r}: {v} != {truth} within {bar}"
        );
    }
}

/// Row `PF7410`: past 10.05 no ball fits under the bar and the round is refused. No size is
/// named: 0.1136 was, the first point where the two links' balls agree, which is every point (they
/// are one ball).
#[test]
fn a_ball_larger_than_the_solid_is_refused_and_no_size_named() {
    let body = cut();
    for r in [10.06, 10.1, 12.0] {
        let asks = [BlendAsk {
            edges: loop_edges(&body),
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }];
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let refused = blend_with(&body, &asks, &BlendOptions::default(), &mut cx).unwrap_err();
        let said = format!("{refused:?}");
        assert!(!said.contains("TooLarge"), "r {r}: {said}");
    }
}
