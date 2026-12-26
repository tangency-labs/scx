// Written for solidcorex. Apache-2.0.
//! A cylinder cut by a plane at 45 degrees, its rims rounded (row `BL44`'s truth). The
//! slanted rim is an ellipse whose curvature at its major ends is `R cos² 45` over... the
//! radius of curvature there is `rho = R / cos² 45 = 2R` measured in the plane, and the
//! ball's centre lies past the edge's own centre of curvature once
//! `r (2 + sqrt 2) R > |C'|² ` (the edge's normal planes meet between it and the centre, so
//! its stations fold): for `R = 5` once `r > 1.46`.
//!
//! Truth: rounding both rims of a convex body by `r` gives its opening, the inner parallel
//! body `K_r` grown back by `r`. Here `K_r` is the same cut cylinder of radius `R - r`, its
//! base raised by `r` and its cut lowered by `r sqrt 2`, so its mean height is
//! `H - r (1 + sqrt 2)`. Steiner's formula gives the total area `S + 2 M r + 4 pi r²` of
//! `K_r`'s area `S` and mean-curvature integral `M` (one trapezoid rule over the rim's
//! turn, a periodic analytic integrand), and each face has its own closed form: the side
//! `2 pi R h`, the base `pi (R - r)²`, the cut `pi (R - r)² / cos 45`, the base's round a
//! quarter torus `2 pi r ((R - r) pi / 2 + r)` (Pappus). The slanted rim's round is the rest.
//!
//! The concave rim (a boss of radius `R` on a block cut at 45 degrees) never folds: the
//! centre lies outside the boss, away from the edge's centre of curvature.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, SQRT_2};
use scx_brep::op::PlainCx;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Face};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The cylinder's radius and its cut's height on the axis.
const R: f64 = 5.0;
const H: f64 = 10.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    with_settings(&Settings::new(), f)
}

fn with_settings<T>(settings: &Settings, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The block whose bottom face is the plane `z = H + y`, its normal `n` up the cut,
/// shifted `shift` along `n`.
fn slab(shift: f64) -> Brep {
    let (s, c) = fmath::sin_cos(FRAC_PI_4);
    let n = Vec3::new(0.0, -s, c);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let y = Vec3::new(0.0, c, s);
    let o = Point3::new(0.0, 0.0, H) - x * 20.0 - y * 20.0 + n * shift;
    let frame = Frame::new(o, n, x).unwrap();
    scx_make::block(
        &frame,
        [mm(40.0); 3],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn cylinder() -> Brep {
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::cylinder(
        &frame,
        mm(R),
        mm(3.0 * H),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The cylinder below the cut (convex rims).
fn cut() -> Brep {
    with_cx(|cx| {
        boolean(&cylinder(), &slab(0.0), BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// A block below the cut with the cylinder standing on it (a concave slanted rim).
fn boss() -> Brep {
    with_cx(|cx| {
        boolean(&slab(-40.0), &cylinder(), BooleanOp::Union, cx)
            .unwrap()
            .body
    })
}

/// The edges whose curve lies on the cylinder and, if `slanted`, on the cut, else not.
fn rims(body: &Brep, slanted: bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [interval.min(), interval.mid(), interval.max()]
                .iter()
                .all(|t| {
                    let p = curve.point(*t);
                    let on_cut = (p.z - H - p.y).abs() < 1e-9;
                    ((p.x * p.x + p.y * p.y).sqrt() - R).abs() < 1e-9 && on_cut == slanted
                })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn rounded(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Brep {
    rounded_under(body, edges, r, &Settings::new())
}

fn rounded_under(body: &Brep, edges: Vec<EdgeId>, r: f64, settings: &Settings) -> Brep {
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    let done = with_settings(settings, |cx| {
        blend_with(body, &asks, &BlendOptions::default(), cx)
            .unwrap()
            .done
            .body
    });
    with_cx(|cx| {
        let report = scx_check::check(&done, cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{report:?}");
        scx_check::contract(&done, cx, Contacts::Refused).unwrap();
    });
    done
}

fn area(f: Face<'_>) -> f64 {
    face_area(
        f,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The cut cylinder's area and mean-curvature integral, radius `r0`, mean height `h`.
fn steiner(r0: f64, h: f64) -> (f64, f64) {
    let n: u32 = 4096;
    let step = 2.0 * PI / f64::from(n);
    let (mut side, mut mean) = (0.0, 0.0);
    for i in 0..n {
        let (s, c) = fmath::sin_cos((f64::from(i) + 0.5) * step);
        let z = h + r0 * s;
        let tang = fmath::hypot(r0, r0 * c);
        side += r0 * z * step;
        mean += (0.5 * z + 0.5 * fmath::acos(-s * fmath::sin(FRAC_PI_4)) * tang) * step;
    }
    let disc = PI * r0 * r0;
    (disc * (1.0 + SQRT_2) + side, mean + PI * r0 * FRAC_PI_2)
}

fn close(what: &str, got: f64, want: f64) {
    assert!((got - want).abs() <= 1e-7 * want, "{what}: {got} != {want}");
}

/// Both rims of the cut cylinder rounded by `r`: each face's area against its closed form.
fn convex(r: f64) {
    let body = cut();
    let mut edges = rims(&body, true);
    assert_eq!(edges.len(), 1);
    edges.extend(rims(&body, false));
    assert_eq!(edges.len(), 2);
    let done = rounded(&body, edges, r);
    let (k, h) = (R - r, H - r * (1.0 + SQRT_2));
    let (s, m) = steiner(k, h);
    let total = s + 2.0 * m * r + 4.0 * PI * r * r;
    let side = 2.0 * PI * R * h;
    let base = PI * k * k;
    let top = base * SQRT_2;
    let torus = 2.0 * PI * r * (k * FRAC_PI_2 + r);
    let (mut planes, mut sides, mut tori, mut rest, mut sum) =
        (vec![], vec![], vec![], vec![], 0.0);
    for f in done.faces() {
        let a = area(f);
        sum += a;
        match f.surface() {
            Surface::Plane(_) => planes.push(a),
            Surface::Cylinder(_) => sides.push(a),
            Surface::Torus(_) => tori.push(a),
            _ => rest.push(a),
        }
    }
    planes.sort_by(f64::total_cmp);
    assert_eq!(
        (planes.len(), sides.len(), tori.len(), rest.len()),
        (2, 1, 1, 1)
    );
    close("base", planes[0], base);
    close("cut", planes[1], top);
    close("side", sides[0], side);
    close("base round", tori[0], torus);
    close("slanted round", rest[0], total - side - base - top - torus);
    close("total", sum, total);
}

#[test]
fn rounds_on_a_slanted_rim_short_of_the_fold_match_their_closed_forms() {
    convex(1.0);
}

#[test]
fn rounds_on_a_slanted_rim_past_the_fold_match_their_closed_forms() {
    for r in [1.5, 2.0, 2.5] {
        convex(r);
    }
}

#[test]
fn a_concave_slanted_rim_rounds_to_a_solid() {
    let body = boss();
    let edges = rims(&body, true);
    assert_eq!(edges.len(), 1);
    for r in [1.0, 1.5, 2.0, 2.5] {
        let done = rounded(&body, edges.clone(), r);
        assert_eq!(done.faces().count(), body.faces().count() + 1);
    }
}

/// Row PF8635: the cut cylinder with its base at `z = 4.7`, 0.3 below the lowest point of the
/// slanted rim (`z = 5` at `y = -5`), and that rim rounded. The round's foot on the wall would
/// stand below the base there, so the round runs over the base's rim and is cut off by the
/// base (from `r` 0.724 on: the wedge is 135 degrees there, the foot `r tan 22.5` down); the
/// chain is one closed edge. Truth, apart from the kernel: the wedge past the ball,
/// integrated over the normal planes of the ball's centre curve ([`centre`]) and cut off at
/// `z = 4.7`, off the volume `25 pi 5.3`. Doubling the stations moves it by less than 2e-7.
#[test]
fn a_round_of_a_slanted_rim_runs_past_the_base_s_rim() {
    let below = scx_make::block(
        &Frame::new(
            Point3::new(-20.0, -20.0, -35.3),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        [mm(40.0); 3],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let body = with_cx(|cx| {
        boolean(&cut(), &below, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    for (r, want) in [(1.0, 402.372_756_3), (0.8, 407.303_688_9)] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let done = rounded_under(
                &body,
                rims(&body, true),
                r,
                &Settings::new().with_proofs(proofs),
            );
            // the round, and the wall in two: it is no ring any more, so its seam divides it
            assert_eq!(done.faces().count(), body.faces().count() + 2);
            let got = scx_mass::volume(
                &done,
                RelAccuracy::new(1e-10).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            close(&format!("volume, r {r}, {proofs:?}"), got, want);
        }
    }
}

/// The ball-centre curve of a round `r` of the slanted rim: the circle of radius `R - r`
/// about the axis, on the plane `r sqrt 2` below the cut.
fn centre(r: f64, theta: f64) -> Point3 {
    let (s, c) = fmath::sin_cos(theta);
    let k = R - r;
    Point3::new(k * c, k * s, H + k * s - r * SQRT_2)
}

/// The angle (about the axis) of the centre nearest `p`, and its distance.
fn nearest_centre(r: f64, p: Point3) -> (f64, f64) {
    let d = |t: f64| (p - centre(r, t)).length();
    let n = 7200;
    let mut best = (0.0, f64::INFINITY);
    for i in 0..n {
        let t = -PI + 2.0 * PI * f64::from(i) / f64::from(n);
        if d(t) < best.1 {
            best = (t, d(t));
        }
    }
    let h = 2.0 * PI / f64::from(n);
    let (mut lo, mut hi) = (best.0 - h, best.0 + h);
    for _ in 0..80 {
        let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if d(a) < d(b) {
            hi = b;
        } else {
            lo = a;
        }
    }
    let t = 0.5 * (lo + hi);
    (t, d(t))
}

/// The slanted rim's arc, cut short by the vertical plane `x = c` (a block taken from the
/// cut cylinder), rounded by `r = 1/2`: the end face's cut on the round, its rib, is the
/// plane's section of the rolling ball's envelope (row `PF1008`). Truth, independent of the
/// round's net: the ball's centres run on the circle of radius `R - r` about the axis, on the
/// plane `r sqrt 2` below the cut ([`centre`]), and the round is every point at distance `r`
/// from it. Each point of the rib is on the end plane and at distance `r` from that circle,
/// within the kernel's zone (observed below 2e-8). The plane meets the arc obliquely, so the
/// rib's points reach past the rails' ends along the spine: the angle of the nearest centre
/// of some point of one rib (the side where the cut leans over the arc) passes both ends'
/// (by 0.016 at `c = 3`, 0.011 at `c = 4.4`, where the plane is near the circle's extreme),
/// the cut running past the rails' span as the run-on's does; the other rib stays between
/// its ends.
#[test]
fn the_cut_of_a_slanted_end_face_on_the_round_reaches_past_the_rails() {
    let r = 0.5;
    let zone = Document::default().resolution().zone().mm();
    for c in [3.0, 4.4] {
        let body = with_cx(|cx| {
            let frame = Frame::new(
                Point3::new(c, -20.0, -5.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
            )
            .unwrap();
            let taken = scx_make::block(&frame, [mm(40.0); 3], &mut PlainCx::new().cx(cx.doc))
                .unwrap()
                .body;
            boolean(&cut(), &taken, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        });
        assert_eq!(rims(&body, true).len(), 1, "c {c}");
        let done = rounded(&body, rims(&body, true), r);
        // the ribs: the edges between the round and the end plane
        let ribs: Vec<_> = done
            .edges()
            .filter(|e| {
                let kinds: Vec<_> = e.uses().map(|u| u.face().surface().clone()).collect();
                kinds.iter().any(|k| matches!(k, Surface::Procedural(_)))
                    && kinds.iter().any(|k| {
                        matches!(k, Surface::Plane(p)
                            if (p.frame().z().x.abs() - 1.0).abs() < 1e-12
                                && (p.frame().origin().x - c).abs() < 1e-9)
                    })
            })
            .collect();
        assert_eq!(
            ribs.len(),
            2,
            "c {c}: the two ribs, one each side of the plane y = 0"
        );
        let mut bulging = 0;
        for e in ribs {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!("c {c}: a rib that is no curve")
            };
            let at: Vec<(f64, f64)> = (0..=40)
                .map(|k| {
                    let t = interval.min() + interval.length() * f64::from(k) / 40.0;
                    let p = curve.point(t);
                    assert!((p.x - c).abs() <= zone, "c {c}: {p:?} off the end plane");
                    nearest_centre(r, p)
                })
                .collect();
            let off = at.iter().map(|&(_, d)| (d - r).abs()).fold(0.0, f64::max);
            assert!(off <= zone, "c {c}: the rib is {off} off the round");
            // the rib's angles about the axis: its two ends are the rails', the rest runs on
            let sign = at[0].0.signum();
            let past = |a: f64| sign * a;
            let (ends, most) = (
                past(at[0].0).max(past(at[40].0)),
                at.iter().map(|&(t, _)| past(t)).fold(f64::MIN, f64::max),
            );
            if most > ends + 5e-3 {
                bulging += 1;
            } else {
                // the other rib runs between its rails' ends and no further
                assert!(
                    most <= ends + 1e-6,
                    "c {c}: the rib reaches {most}, the ends {ends}"
                );
            }
        }
        assert_eq!(bulging, 1, "c {c}: ribs reaching past their rails");
    }
}

/// Row PF2482 (research 99, fast mode F2c): the slanted rim's round under `Proofs::Defer` is
/// the pin's sampled fit of its net, its bounds deferred, never a decision changed. The
/// body has the faces of the Prove body, kind for kind, passes the same checks, and each
/// face's area is within what the approximation tolerance allows of the Prove face's (the
/// net is another fit of the round, about 3e-7 relative on the round's area at r 1, where
/// the Prove areas match their closed forms to 1e-7); the slanted round's
/// edges owe `BlendNet` (`op::deferred`), and the Prove body owes nothing deferred. The
/// sampled warnings (parity debt) are the same under both.
#[test]
fn a_slanted_rims_round_under_defer_has_its_bounds_deferred() {
    use scx_brep::op::{Proofs, deferred, sampled_warnings};
    use scx_num::cert::Owed;
    let body = cut();
    let mut edges = rims(&body, true);
    edges.extend(rims(&body, false));
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }];
    let built = |proofs: Proofs| {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend_with(&body, &asks, &BlendOptions::default(), &mut cx)
            .unwrap()
            .done
            .body
    };
    let (proved, fast) = (built(Proofs::Prove), built(Proofs::Defer));
    with_cx(|cx| {
        let report = scx_check::check(&fast, cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{report:?}");
        scx_check::contract(&fast, cx, Contacts::Refused).unwrap();
    });
    let kinds = |b: &Brep| {
        b.faces()
            .map(|f| core::mem::discriminant(f.surface()))
            .collect::<Vec<_>>()
    };
    assert_eq!(kinds(&fast), kinds(&proved));
    assert_eq!(
        (fast.edges().count(), fast.vertices().count()),
        (proved.edges().count(), proved.vertices().count())
    );
    // the net is another fit of the same round (other knots), within the approximation
    // tolerance `t` of it where the Prove net is: a face moved by at most `t` along its
    // normal changes its area by at most about `t A / r` (twice its mean curvature, at most
    // `1 / r` on the round), and its neighbours, cut by it, by less; the Prove areas match
    // their closed forms to 1e-7 (`convex`)
    let t = Document::default().resolution().approx().mm();
    for (a, b) in fast.faces().zip(proved.faces()) {
        let (a, b) = (area(a), area(b));
        assert!((a - b).abs() <= t * b, "{a} != {b} (t {t})");
    }
    assert!(deferred(&proved).is_empty());
    let owed = deferred(&fast);
    assert!(!owed.is_empty());
    assert!(owed.iter().all(|(_, o)| *o == Owed::BlendNet), "{owed:?}");
    assert_eq!(sampled_warnings(&fast), sampled_warnings(&proved));
}

/// The decision site `SampledTrace`'s twin (row PF3742, named in `Owed::SampledTrace`'s doc):
/// the slanted rim's round, marched on the cut and the cylinder, is traced by the pin's sampled
/// trace under `Proofs::Sample` only. Under Prove and Defer nothing in the body is decided;
/// under Sample its edges are, owing `SampledTrace`. Each body has the Prove body's faces,
/// kind for kind, and its counts, passes the import check, and each face's area is within the
/// approximation tolerance of the Prove face's (as the Defer twin above).
#[test]
fn a_round_is_traced_by_samples_under_sample_only() {
    use scx_brep::op::{Proofs, decided};
    use scx_num::cert::Owed;
    let body = cut();
    let mut edges = rims(&body, true);
    edges.extend(rims(&body, false));
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }];
    let built = |proofs: Proofs| {
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend_with(&body, &asks, &BlendOptions::default(), &mut cx)
            .unwrap()
            .done
            .body
    };
    let proved = built(Proofs::Prove);
    let kinds = |b: &Brep| {
        b.faces()
            .map(|f| core::mem::discriminant(f.surface()))
            .collect::<Vec<_>>()
    };
    let t = Document::default().resolution().approx().mm();
    for (proofs, sampled) in [
        (Proofs::Prove, false),
        (Proofs::Defer, false),
        (Proofs::Sample, true),
    ] {
        let out = if proofs == Proofs::Prove {
            proved.clone()
        } else {
            built(proofs)
        };
        with_cx(|cx| {
            let report = scx_check::check(&out, cx, Scope::Import).unwrap();
            assert_eq!(report.class, Class::Solid, "{proofs:?}: {report:?}");
            scx_check::contract(&out, cx, Contacts::Refused).unwrap();
        });
        assert_eq!(kinds(&out), kinds(&proved), "{proofs:?}");
        assert_eq!(
            (out.edges().count(), out.vertices().count()),
            (proved.edges().count(), proved.vertices().count()),
            "{proofs:?}"
        );
        for (a, b) in out.faces().zip(proved.faces()) {
            let (a, b) = (area(a), area(b));
            assert!((a - b).abs() <= t * b, "{proofs:?}: {a} != {b} (t {t})");
        }
        let traced = decided(&out).iter().any(|(_, o)| *o == Owed::SampledTrace);
        assert_eq!(traced, sampled, "{proofs:?}: {:?}", decided(&out));
    }
}
