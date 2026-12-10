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

use scx_blend::{BlendAsk, BlendOptions, InsertError, PlanError, Size, TraceError, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_make::{cylinder, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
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
    let doc = Document::default();
    let ball = sphere(frame, mm(25.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let axis = Frame::new(
        Point3::new(0.0, -30.0, 10.1),
        Vec3::new(0.0, 1.0, 0.0),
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

/// At 6 the pin refuses the round as too large, naming about 3.72: the largest ball that
/// touches the cylinder's seam, `(297.99 - y^2) / 80`, since its rails no longer cross that
/// seam. The seam is no edge of the solid: the ball's centres at 6 are
/// the closed loop `y^2 = 22.01 - 20.2 z` on the sphere of radius 19 and the cylinder of
/// radius 21, so the round exists, and scx builds it at the opening's volume
/// ([`opened_volume`], 29812.248).
#[test]
fn a_loop_through_two_knife_tips_rounds_past_the_cylinder_seam() {
    let body = cut();
    let (v, truth) = (rounded(&body, 6.0), opened_volume(6.0));
    assert!((v - truth).abs() < 1e-6, "{v} != {truth}");
}

/// At 8 (row `PF1150`, post-parity) the round exists, at the opening's volume 22902.959, but
/// scx refuses it, as the pin does (`JoinRailMissesSideEdge` past 3.72). The ball's centres
/// are the closed loop `y^2 = -342.01 - 464.6 sin psi` on the cylinder of radius 23
/// (`|y| <= 11.07`, below the hole), and the long edge's normal plane at the cylinder's seam
/// vertex `(15, 17.26, 10.1)` meets that circle family only at `|y| >= 11.67`: no ball lies
/// in the plane where the link ends, so the centre spine between the link's end planes
/// (which builds r 2 to 6) has no end sections, and the knife tip's own station is not
/// solved. The refusal is typed: no section at the long edge's middle.
#[test]
fn a_loop_through_two_knife_tips_at_8_is_refused_with_no_section_at_the_tip() {
    let body = cut();
    let asks = [BlendAsk {
        edges: loop_edges(&body),
        size: Size::Radius(mm(8.0)),
        section: Section::Circle,
    }];
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let Err(err) = blend_with(&body, &asks, &BlendOptions::default(), &mut cx) else {
        panic!("refused");
    };
    assert!(
        matches!(
            err,
            InsertError::Plan(PlanError::Trace {
                cause: TraceError::Station { .. },
                ..
            })
        ),
        "{err:?}"
    );
    // the round exists: the other route's volume at 8
    assert!((opened_volume(8.0) - 22902.959113978177).abs() < 1e-6);
}

/// The loop rounded at radius `r`, the body checked clean: its volume, and how far that may
/// stand from the opening's by the round's own stated accuracy: each round face is traced
/// within the document's approximation tolerance of the rolling ball's surface, so its
/// volume within that times the round faces' area, plus the volume's own error estimate.
fn rounded_with_bar(body: &Brep, r: f64) -> (f64, f64) {
    let asks = [BlendAsk {
        edges: loop_edges(body),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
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
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(x, 0.0, 0.0),
    )
    .unwrap();
    let body = cut_with_sphere(&f);
    let ((v, bar), truth) = (rounded_with_bar(&body, r), opened_volume(r));
    assert!(
        (v - truth).abs() <= bar,
        "seam x {x} r {r}: {v} != {truth} within {bar}"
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

/// Rows `PF2688`, `PF2644` (SolidCraft's body, the sphere's seam at -X, at r 6): edge 9's
/// normal plane turns tangent to the centres' path at t 53.06, where the stations' branch
/// ends (`κ (x - c) · N` stays under 0.3 on it), so the edge's own march stalled there an ulp
/// at a time. No station is proved there, so the run goes on the centre curve, decided up
/// front. The top edge's sections across the +X knife tip then include balls whose sphere
/// foot lies past the end of the sphere's parameter domain (on its continuation, outside
/// the body), which the band-cut check had judged a cut (`TooLarge`, fits 5.48); they are not
/// judged now. The round builds to the opening's volume, as with the seam at +X. The pin
/// refuses it (docs/12 `round-refused-on-a-seam`).
#[test]
fn the_round_with_the_seam_at_minus_x_at_6_builds_to_the_opening() {
    rounds_to_the_opening(-1.0, 6.0);
}
