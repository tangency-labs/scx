// Written for solidcorex. Apache-2.0.
//! solidcore's ball-rim blend tests (batch D3 of row PF5057) restated on
//! [`scx_blend::blend`]: chamfers of the rim where a ball meets a plate's face, measured
//! against the closed form of the ring they take off, and a round of a rim that touches
//! another edge. Each test names its solidcore test and path.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, InsertError, PlanError, Size, SizeError, TraceError, blend};
use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{
    block, chain, chamfer, cut, edge_at, frame, mm, refused, rel, round, sound, union, vol, with_cx,
};

/// The ball of radius `r` about `c`, its poles along z.
fn ball(c: [f64; 3], r: f64) -> Brep {
    let f = frame(c, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    with_cx(|cx| scx_make::sphere(&f, mm(r), cx).unwrap().body)
}

/// solidcore's `sphere_on_plate` with the face square to z: a plate `r` thick and `5 r`
/// across with its face on z = 0, on the side `side` gives, and a ball of radius `r` about
/// the origin joined to it (a nub) or cut from it (a socket).
fn sphere_on_plate(r: f64, side: f64, op: BooleanOp) -> Brep {
    let z0 = if side > 0.0 { 0.0 } else { -r };
    let plate = block([-2.5 * r, -2.5 * r, z0], [5.0 * r, 5.0 * r, r]);
    let b = ball([0.0; 3], r);
    match op {
        BooleanOp::Union => union(&plate, &b),
        _ => cut(&plate, &b),
    }
}

/// solidcore's `NUB_AND_SOCKET`: (the boolean, the plate's side).
const NUB_AND_SOCKET: [(BooleanOp, f64); 3] = [
    (BooleanOp::Union, 1.0),
    (BooleanOp::Union, -1.0),
    (BooleanOp::Subtract, 1.0),
];

/// The edges of `b` on the circle of radius `r` about the origin in z = 0 (solidcore's
/// `circle_edges` about z): every sample of the edge lies on it.
fn rim(b: &Brep, r: f64) -> Vec<EdgeId> {
    let on = |q: Point3| (fmath::hypot(q.x, q.y) - r).abs() < 1e-9 * r && q.z.abs() < 1e-9 * r;
    let rim: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=8)
                .map(|k| interval.min() + interval.length() * f64::from(k) / 8.0)
                .all(|t| on(curve.point(t)))
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!rim.is_empty(), "no edge on the rim of {r}");
    rim
}

/// solidcore's `sphere_on_plane_chamfer`: what a chamfer `d` of the rim of a ball of radius
/// `r` centred on a plate's face adds as a nub or takes off as a socket, each foot `d` from
/// the edge along its face (ruling D59, row `PF5783`; solidcore takes the straight distance,
/// docs/12 `chamfer-section-chord-setback`), by Pappus about the ball's axis square to the
/// face. In a half-plane through the axis the chamfer's line runs from `(r + d, 0)` on the
/// face to the point `d` round the ball, a turn of `t = d / r`; the section is that triangle
/// with the edge less the ball's circular segment, whose moment is `r^3 sin t (1 - cos t) / 6`.
fn sphere_on_plane_chamfer(r: f64, d: f64) -> f64 {
    let t = d / r;
    let (s, c) = (fmath::sin(t), fmath::cos(t));
    let triangle = 0.5 * d * r * s * (2.0 * r + d + r * c) / 3.0;
    let segment = r * r * r * s * (1.0 - c) / 6.0;
    2.0 * PI * (triangle - segment)
}

/// solidcore's `open_socket_chamfer`: what a chamfer `d` takes off the rim of a ball's
/// socket of radius `r` centred in a plate's top face, `gap` from the plate's side. At the
/// depth `z` the chamfer's cone has the radius `r + d` on the face falling to `r cos t` at
/// `r sin t` (`t = d / r`, the foot `d` round the ball: ruling D59), and the ball
/// `sqrt(r^2 - z^2)`; the discs of both, cut off at the side, are
/// summed over the depth by Simpson's rule (20 000 steps).
fn open_socket_chamfer(r: f64, gap: f64, d: f64) -> f64 {
    let disc = |rho: f64| {
        let past = if rho > gap {
            rho * rho * fmath::acos(gap / rho) - gap * (rho * rho - gap * gap).sqrt()
        } else {
            0.0
        };
        PI * rho * rho - past
    };
    let t = d / r;
    let (s, c) = (fmath::sin(t), fmath::cos(t));
    let n = 20_000_u32;
    let step = r * s / f64::from(n);
    (0..=n)
        .map(|i| {
            let weight = match i {
                0 => 1.0,
                _ if i == n => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            let z = step * f64::from(i);
            let cone = r + d + (r * c - r - d) * z / (r * s);
            weight * step / 3.0 * (disc(cone) - disc((r * r - z * z).sqrt()))
        })
        .sum()
}

/// The chamfer `d` of the whole rim of a ball of radius `r` on a plate builds one sound
/// solid that changes the volume by [`sphere_on_plane_chamfer`] to 1e-6 of it.
fn chamfers_by_the_closed_form(case: &str, b: &Brep, r: f64, d: f64) {
    let after = chamfer(b, &rim(b, r), d).unwrap_or_else(|e| panic!("{case}: {e:?}"));
    sound(case, &after);
    let (change, want) = ((vol(&after) - vol(b)).abs(), sphere_on_plane_chamfer(r, d));
    assert!(rel(change, want) < 1e-6, "{case}: {change} vs {want}");
}

/// solidcore's
/// `a_chamfer_of_a_ball_socket_open_at_a_plate_s_side_builds_between_sizes_that_did`
/// (solidcore/crates/solidcore-ops/tests/blend.rs, #32021): the rim of a ball's socket that
/// opens through a plate's side, chamfered at sizes whose edge on the ball still ends on the
/// side, on each of the plate's four sides. Each builds a sound solid less the closed form
/// ([`open_socket_chamfer`]) to 1e-6 of it.
#[test]
fn a_chamfer_of_a_ball_socket_open_at_a_plate_s_side_builds_between_sizes_that_did() {
    for (r, gap, sizes) in [
        (5.0, 4.0, [2.1, 2.3, 2.5]),
        (7.5, 6.5, [1.9, 2.5, 3.0]),
        (10.0, 8.0, [3.6, 4.6, 5.0]),
    ] {
        for (axis, sign) in [(0, 1.0), (0, -1.0), (1, 1.0), (1, -1.0)] {
            let mut origin = [-30.0, -30.0, -20.0];
            origin[axis] = if sign > 0.0 { gap - 60.0 } else { -gap };
            let b = cut(&block(origin, [60.0, 60.0, 20.0]), &ball([0.0; 3], r));
            let before = vol(&b);
            let edges = rim(&b, r);
            for d in sizes {
                let case = format!("ball {r}, side {sign} on axis {axis} at {gap}, chamfer {d}");
                let after = chamfer(&b, &edges, d)
                    .unwrap_or_else(|e| panic!("{case}: the chamfer does not build: {e:?}"));
                sound(&case, &after);
                let (taken, want) = (before - vol(&after), open_socket_chamfer(r, gap, d));
                assert!(
                    (taken - want).abs() <= 1e-6 * want,
                    "{case}: it took off {taken}, not {want}"
                );
            }
        }
    }
}

/// SolidCraft's design of #32012 (row `PF7241`): a 40 x 30 x 10 plate with a ball's pocket of
/// radius 5 in its top, 6 from its side, the whole rim chamfered 2, so past the side. It takes
/// off the cone cut off at the side ([`open_socket_chamfer`]): 62.128810801355 with 2 along
/// each face (ruling D59; the pocket's meridian section swept over the angle inside the side
/// gives the same to 1e-12). SolidCraft's test holds 62.454944260573, the same integral with
/// a straight 2 on the ball. The same at 0.8 of the size takes off 0.512 of it.
///
/// The NURBS twin is put on its ball and takes off the same. At radius 4, about the origin and x 2048,
/// the products `w P` of the ball's pole are exact and the net's own side is proved. At radius 5 they
/// round apart: the net is taken with its poles made points, which the result says
/// (`PolesMadePoints`, row `PF7505`). With geometry promotion disabled every twin is refused.
#[test]
fn a_ball_pocket_s_chamfer_runs_past_the_plate_s_side() {
    let formula = open_socket_chamfer(5.0, 6.0, 2.0);
    assert!((formula - 62.128_810_801_355).abs() < 1e-7, "{formula}");
    for (x, r, rounded) in [
        (0.0, 5.0, true),
        (2000.0, 5.0, true),
        (0.0, 4.0, false),
        (2048.0, 4.0, false),
    ] {
        let k = r / 5.0;
        let want = 62.128_810_801_355 * k * k * k;
        let plate = block(
            [x - 20.0 * k, -24.0 * k, -10.0 * k],
            [40.0 * k, 30.0 * k, 10.0 * k],
        );
        let plain = cut(&plate, &ball([x, 0.0, 0.0], r));
        let twin = scx_bodyq::nurbs_twin(&plain, &[]).unwrap().body;
        for (form, b, promoted, builds) in [
            ("analytic", &plain, true, true),
            ("analytic", &plain, false, true),
            ("NURBS", &twin, true, true),
            ("NURBS", &twin, false, false),
        ] {
            let case = format!("{form} of {r} at x {x}, promotion {promoted}");
            let edges: Vec<EdgeId> = b
                .edges()
                .filter(|e| {
                    let EdgeShape::Curve { curve, interval } = e.shape() else {
                        return false;
                    };
                    [interval.min(), interval.min() + 0.37 * interval.length()]
                        .into_iter()
                        .all(|t| {
                            let q = curve.point(t);
                            (fmath::hypot(q.x - x, q.y) - r).abs() < 1e-7 && q.z.abs() < 1e-7
                        })
                })
                .map(scx_brep::Edge::id)
                .collect();
            assert!(!edges.is_empty(), "{case}: no rim");
            let doc = scx_brep::Document::default();
            let settings = Settings::new().with_geometry_promotion_disabled(!promoted);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let ask = BlendAsk {
                edges,
                size: Size::Chamfer(Chamfer::Equal(mm(2.0 * k))),
                section: Section::Chord,
            };
            let done = blend(b, &[ask], cx).map(|b| b.done);
            if !builds {
                let e = refused(done.map(|d| d.body));
                assert_eq!(e.name(), "blend_unrolled", "{case}: {e:?}");
                continue;
            }
            let done = done.unwrap_or_else(|e| panic!("{case}: {e:?}"));
            let made: Vec<f64> = (done.report.warnings.iter())
                .filter_map(|w| match w.kind {
                    WarningKind::PolesMadePoints { by, within } => {
                        assert!(by < within && within.mm() < 1e-9, "{case}: {within:?}");
                        Some(by.mm())
                    }
                    _ => None,
                })
                .collect();
            let said = usize::from(rounded && form == "NURBS");
            assert_eq!(made.len(), said, "{case}: {made:?}");
            assert!(
                made.iter().all(|&by| by > 0.0 && by < 1e-12),
                "{case}: {made:?}"
            );
            let after = done.body;
            sound(&case, &after);
            let taken = vol(b) - vol(&after);
            assert!((taken - want).abs() < 1e-6, "{case}: {taken}");
            // the pocket is the ball itself in both, put there on the twin
            let ball = after.faces().any(
                |f| matches!(f.surface(), Surface::Sphere(s) if (s.radius().mm() - r).abs() < 1e-6),
            );
            assert!(ball, "{case}: the pocket is no sphere");
        }
    }
}

/// Row `PF7505` (t2 1260X): the same pocket with the whole part tilted, the ball's seam toward the plate's
/// open side, so the chamfer runs past the side across the seam. The twin's ball is a net, and it takes
/// off what the analytic pocket does, its repair said once.
#[test]
fn a_tilted_ball_pocket_s_chamfer_runs_past_the_side_across_its_seam() {
    let want = 62.128_810_801_355;
    for (o, z, x) in [
        ([0.0; 3], [0.3, -0.4, 0.86], [1.0, 0.2, 0.0]),
        ([2000.0, 0.3, -1.7], [-0.5, 0.2, 0.7], [0.3, 1.0, 0.1]),
    ] {
        let up = frame(o, z, x);
        let [ax, ay, az] = [up.x(), up.y(), up.z()].map(Vec3::from);
        let corner = up.origin() + ax * -20.0 + ay * -24.0 + az * -10.0;
        let (plate, ball) = with_cx(|cx| {
            let f = Frame::new(corner, az, ax).unwrap();
            let plate = scx_make::block(&f, [mm(40.0), mm(30.0), mm(10.0)], cx).unwrap();
            let f = Frame::new(up.origin(), az, ay).unwrap();
            (plate.body, scx_make::sphere(&f, mm(5.0), cx).unwrap().body)
        });
        let plain = cut(&plate, &ball);
        let twin = scx_bodyq::nurbs_twin(&plain, &[]).unwrap();
        assert!(twin.kept.is_empty(), "{:?}", twin.kept);
        for (form, b) in [("analytic", &plain), ("NURBS", &twin.body)] {
            let case = format!("{form} at {o:?}");
            let edges: Vec<EdgeId> = (b.edges())
                .filter(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => [0.0, 0.37, 1.0].iter().all(|k| {
                        let d = curve.point(interval.min() + k * interval.length()) - up.origin();
                        d.dot(az).abs() < 1e-7 && (d.length() - 5.0).abs() < 1e-7
                    }),
                    EdgeShape::Collapsed => false,
                })
                .map(scx_brep::Edge::id)
                .collect();
            assert!(!edges.is_empty(), "{case}: no rim");
            let ask = BlendAsk {
                edges,
                size: Size::Chamfer(Chamfer::Equal(mm(2.0))),
                section: Section::Chord,
            };
            let done = with_cx(|cx| blend(b, &[ask], cx).map(|b| b.done));
            let done = done.unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &done.body);
            let taken = vol(b) - vol(&done.body);
            assert!((taken - want).abs() < 1e-6, "{case}: {taken}");
            let made = (done.report.warnings.iter())
                .filter(|w| matches!(w.kind, WarningKind::PolesMadePoints { .. }))
                .count();
            assert_eq!(made, usize::from(form == "NURBS"), "{case}");
        }
    }
}

/// The first positive root of `(1 + x) cos x = 1`: the line of a chamfer `x` times a ball's
/// radius, each foot its size along its face (ruling D59), touches the ball at its foot there.
/// The foot on the plate is `r + d` from the ball's centre, the one on the ball seen from it
/// square to the line, so `(r + d) cos(d / r) = r`.
const TOUCHES: f64 = 1.065_378_989_7;

/// The chamfer `d` of the rim `edges` of the hollow `b` is refused as one whose line runs through
/// the ball, before its foot on it, and names the size that does not: [`TOUCHES`] of the ball's
/// radius `r`, whatever was asked (Brett's ruling D107, row `PF5108`).
fn refused_past_the_touch(case: &str, b: &Brep, edges: &[EdgeId], r: f64, d: f64) -> f64 {
    let err = refused(chamfer(b, edges, d));
    let InsertError::Plan(PlanError::Trace {
        cause:
            TraceError::Size {
                cause:
                    ref cause @ SizeError::ChamferThroughFace {
                        face,
                        fits: Some(fits),
                        ..
                    },
                ..
            },
        ..
    }) = err
    else {
        panic!("{case}: {err:?}");
    };
    let on = b.face(face).unwrap().surface();
    assert!(matches!(on, Surface::Sphere(_)), "{case}");
    let fits = fits.mm();
    assert!((fits - TOUCHES * r).abs() < 1e-9 * r, "{case}: {fits}");
    let named = format!("a chamfer of {fits} mm clears it");
    assert!(cause.to_string().contains(&named), "{case}: {cause}");
    fits
}

/// solidcore's `a_chamfer_of_a_balls_pocket_takes_off_what_was_asked_or_is_refused`
/// (solidcore/crates/solidcore-ops/tests/blend.rs, #32168's table): a ball's pocket in a
/// plate 60 x 60 x 20, its centre on the top. A chamfer of its rim takes off its closed form
/// ([`sphere_on_plane_chamfer`]) to 1e-6 up to the size whose line touches the ball at its foot
/// ([`TOUCHES`]), and is refused past it, naming that size, which builds (Brett's ruling D107:
/// a cut does not fill a hollow; solidcore refuses every size past the ball's radius). The last
/// case's pocket breaks out through the plate's side, its centre 2.5 from it; it is refused (the
/// chamfer is wider than the ball).
#[test]
fn a_chamfer_of_a_balls_pocket_takes_off_what_was_asked_or_is_refused() {
    let pocket = |r: f64, side: f64| {
        cut(
            &block([side - 60.0, -30.0, -20.0], [60.0, 60.0, 20.0]),
            &ball([0.0; 3], r),
        )
    };
    for (r, builds, past) in [
        (
            5.0,
            &[4.0, 4.9, 5.0, 5.2, 5.326][..],
            &[5.327, 5.5, 6.0, 6.2, 6.5, 7.0, 7.05, 8.5][..],
        ),
        (3.0, &[2.94, 3.0, 3.19][..], &[3.2, 3.9, 4.2][..]),
    ] {
        let b = pocket(r, 30.0);
        for &d in builds {
            chamfers_by_the_closed_form(&format!("ball {r}, chamfer {d}"), &b, r, d);
        }
        for &d in past {
            let case = format!("ball {r}, chamfer {d}");
            let fits = refused_past_the_touch(&case, &b, &rim(&b, r), r, d);
            chamfers_by_the_closed_form(&format!("{case}: the {fits} named"), &b, r, fits);
        }
    }
    let open = pocket(5.0, 2.5);
    let err = refused(chamfer(&open, &rim(&open, 5.0), 7.0));
    assert!(
        matches!(
            err,
            InsertError::Plan(PlanError::Trace {
                cause: TraceError::Size {
                    cause: SizeError::ChamferThroughFace { .. },
                    ..
                },
                ..
            })
        ),
        "{err:?}"
    );
}

/// solidcore's `a_chamfer_of_a_large_balls_rim_is_measured_along_the_ball`
/// (solidcore/crates/solidcore-ops/tests/blend.rs): the rim of a large ball's pocket or of a
/// large ball on a plate, split at the ball's seam, is measured on the ball's curve whatever
/// its size: each takes off or adds the closed form ([`sphere_on_plane_chamfer`]) to 1e-6.
#[test]
fn a_chamfer_of_a_large_balls_rim_is_measured_along_the_ball() {
    for (r, d) in [
        (100.0, 90.0),
        (300.0, 150.0),
        (300.0, 240.0),
        (300.0, 290.0),
    ] {
        for (op, side) in NUB_AND_SOCKET {
            let case = format!("ball of {r}, plate on {side}, {op:?}, {d}");
            chamfers_by_the_closed_form(&case, &sphere_on_plate(r, side, op), r, d);
        }
    }
}

/// solidcore's `a_chamfer_wider_than_the_ball_beside_its_rim_is_refused_at_every_size`
/// (solidcore/crates/solidcore-ops/tests/blend.rs, #32168 on balls of other sizes), as Brett's
/// ruling D107 has it (row `PF5108`). Past the size whose line touches the ball at its foot
/// ([`TOUCHES`]) the line runs through the ball before it comes to the foot asked. As a pocket
/// (a cut, which would fill the hollow there) the chamfer is refused, naming that size. As a
/// ball standing on the plate (a fill) it builds, the sliver of the ball past the line shaved
/// off; the change is the closed form still ([`sphere_on_plane_chamfer`], what it adds less what
/// it shaves). Past a quarter of the ball no chamfer of the size asked is on its curve, and both
/// are refused. Every size short of the touch has its closed form to 1e-6.
#[test]
fn a_chamfer_wider_than_the_ball_beside_its_rim_is_refused_at_every_size() {
    for r in [5.0, 30.0, 300.0] {
        for (op, side) in NUB_AND_SOCKET {
            let b = sphere_on_plate(r, side, op);
            let edges = rim(&b, r);
            let cuts = matches!(op, BooleanOp::Subtract);
            let case = |x: f64| format!("ball of {r}, plate on {side}, {op:?}, {x} r");
            for x in [0.04, 0.5, 0.9, 1.01, 1.065] {
                chamfers_by_the_closed_form(&case(x), &b, r, x * r);
            }
            for x in [1.0654, 1.1, 1.2, 1.23, 1.3, 1.4, 1.41, 1.42] {
                if cuts {
                    refused_past_the_touch(&case(x), &b, &edges, r, x * r);
                } else {
                    chamfers_by_the_closed_form(&case(x), &b, r, x * r);
                }
            }
            for x in [1.7, 1.99, 2.1] {
                if cuts {
                    refused_past_the_touch(&case(x), &b, &edges, r, x * r);
                } else {
                    refused(chamfer(&b, &edges, x * r));
                }
            }
        }
    }
}

/// solidcore's `a_round_of_a_rim_touching_another_edge_is_refused_on_every_side`
/// (solidcore/crates/solidcore-ops/tests/blend.rs, #32171): a pocket (a ball, a countersink,
/// a hole 8 deep) whose rim touches a plate's side edge at one point, and a dome whose foot
/// touches the foot of a wall there, rounded with the rim's tangent chain (which runs on to
/// the side edge, so all four edges at the touch are blended), are refused at every one of
/// the four sides at every size of the report: the face between them closes to a point. The
/// pin names the touch as where (`FaceClosesToPoint`); here any refusal is the answer, as the
/// pin's own +x case (the rim's seam at the touch) takes any.
#[test]
fn a_round_of_a_rim_touching_another_edge_is_refused_on_every_side() {
    let sides = [
        ((1.0, 0.0), [5.0, -20.0, 20.0], [15.0, 40.0, 10.0]),
        ((-1.0, 0.0), [-20.0, -20.0, 20.0], [15.0, 40.0, 10.0]),
        ((0.0, 1.0), [-20.0, 5.0, 20.0], [40.0, 15.0, 10.0]),
        ((0.0, -1.0), [-20.0, -20.0, 20.0], [40.0, 15.0, 10.0]),
    ];
    let mut wrong = Vec::new();
    for ((dx, dy), corner, extent) in sides {
        let at = |d: f64, z: f64| [d * dx, d * dy, z];
        let plate = || block([-20.0, -20.0, 0.0], [40.0, 40.0, 20.0]);
        let upright = |base: [f64; 3]| frame(base, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let countersink = with_cx(|cx| {
            scx_make::cone(&upright(at(15.0, 12.0)), [mm(3.0), mm(5.0)], mm(8.0), cx)
                .unwrap()
                .body
        });
        let hole = with_cx(|cx| {
            scx_make::cylinder(&upright(at(15.0, 12.0)), mm(5.0), mm(8.0), cx)
                .unwrap()
                .body
        });
        let walled = union(&plate(), &block(corner, extent));
        let pocket = |r: f64| cut(&plate(), &ball(at(20.0 - r, 20.0), r));
        let cases: [(&str, &[f64], Brep, [f64; 3]); 6] = [
            (
                "ball 5",
                &[0.2, 0.5, 1.0, 2.0, 3.0],
                pocket(5.0),
                at(10.0, 20.0),
            ),
            ("ball 8", &[1.0, 3.0], pocket(8.0), at(4.0, 20.0)),
            ("ball 3", &[1.0], pocket(3.0), at(14.0, 20.0)),
            (
                "countersink",
                &[1.0, 3.0],
                cut(&plate(), &countersink),
                at(10.0, 20.0),
            ),
            ("hole", &[1.0], cut(&plate(), &hole), at(10.0, 20.0)),
            (
                "dome",
                &[1.0],
                union(&walled, &ball([0.0, 0.0, 20.0], 5.0)),
                at(-5.0, 20.0),
            ),
        ];
        for (name, rounds, body, rim) in cases {
            let edges = chain(&body, &[edge_at(&body, rim)]);
            for &size in rounds {
                if let Ok(after) = round(&body, &edges, size) {
                    wrong.push(format!(
                        "{name} at ({dx}, {dy}), round {size}: built, {}",
                        vol(&after)
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
