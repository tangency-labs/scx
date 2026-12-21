// Written for solidcorex. Apache-2.0.
//! Rows `PF6218` (Brett's case-lab report 59771d78, `sphere_box` point
//! `edges_all_seam_corner`) and `PF5932` (points `edges_both`, `edges_all`): a square box
//! standing out of the top of a sphere, united with it, and every edge rounded in one blend:
//! the junction loop (concave), the box's four upright edges and its four top edges (convex).
//!
//! Where an upright edge meets the sphere, one convex round meets two concave ones (a Mixed
//! corner). Every edge rounded at the asked radius is the box's edges rounded first and the
//! junction then rounded along the loop they leave on the sphere: the ball rolls on the
//! sphere and on the box's flat sides (tori) and round the upright rounds' cylinders (canal
//! surfaces, the ball's centre on the cylinder of radius 2r about the upright's axis and on
//! the sphere of radius R + r). It is the closing of the sphere united with the opened box.
//!
//! Truth (docs/12 `pin-sphere-box-mixed-corner-not-rolled`): the volume as the sphere, the
//! opened box over the sphere's top and the junction round's band integrated over its
//! parametric surface (`z dx^dy`, the band's arcs between the ball's two contacts, Gauss-
//! Legendre in both directions, 24 to 64 points agreeing to 1e-12), less the sphere's top
//! under the band. The pin builds the same body in two steps (round the box's convex edges,
//! unite, round the junction) to 1e-11 of it, at every turn. The solid does not depend on the
//! box's turn about z (the sphere's seam through a face's middle at turn 0, through the
//! upright edge at the corner's turn): one truth for both.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, InsertError, RollWhy, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::Scope;
use scx_make::{block, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

const R: f64 = 10.0;

/// Brett's point's truth (the 6 mm box, every edge rounded 1).
const TRUTH_6: f64 = 4_302.054_064_896_564;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    with_cx_on(proofs, true, f)
}

/// [`with_cx`] with geometry promotion on (the default) or, `promotes` false, disabled (row
/// `PF6194`).
fn with_cx_on<T>(proofs: Proofs, promotes: bool, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(!promotes),
        Scratch::new(),
        Stop::new(),
    );
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The case lab's box: `w` square, its bottom `sink` below the junction's lowest point, its
/// top `rise` above the sphere's, turned by `turn` radians about z.
struct Placed {
    w: f64,
    rise: f64,
    sink: f64,
    turn: f64,
}

/// The sphere united with the box.
fn joined(b: &Placed, proofs: Proofs) -> Brep {
    with_cx(proofs, |cx| {
        let ball = sphere(&Frame::WORLD, mm(R), cx).unwrap().body;
        let hd = fmath::hypot(b.w, b.w) / 2.0;
        let bottom = (R * R - hd * hd).sqrt() - b.sink;
        let top = R + b.rise;
        let (s, c) = fmath::sin_cos(b.turn);
        // the box's own corner (-w/2, -w/2), turned
        let at = Point3::new(
            -0.5 * b.w * c + 0.5 * b.w * s,
            -0.5 * b.w * s - 0.5 * b.w * c,
            bottom,
        );
        let f = Frame::new(at, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
        let block = block(&f, [mm(b.w), mm(b.w), mm(top - bottom)], cx)
            .unwrap()
            .body;
        boolean(&ball, &block, BooleanOp::Union, cx).unwrap().body
    })
}

/// Every edge between two faces (all but the sphere's seam): the junction loop, the box's
/// upright edges and, with `top`, its top edges (the edges whose ends are both on the top).
fn edges(body: &Brep, b: &Placed, top: bool) -> Vec<EdgeId> {
    let z_top = R + b.rise;
    body.edges()
        .filter(|e| {
            let faces: Vec<_> = e.fins().map(|f| f.face).collect();
            let on_top = e
                .ends()
                .iter()
                .all(|&v| (body.vertex(v).unwrap().point().z - z_top).abs() < 1e-9);
            faces.len() == 2 && faces[0] != faces[1] && (top || !on_top)
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `asks` on `body` in one blend under `proofs`: built and Full-clean; `what` names it.
fn blended(body: &Brep, asks: &[BlendAsk], proofs: Proofs, what: &str) -> Brep {
    let out = with_cx(proofs, |cx| {
        blend_with(body, asks, &BlendOptions::default(), cx)
            .unwrap_or_else(|e| panic!("{what}, {proofs:?}: {e}"))
            .done
            .body
    });
    let found = with_cx(proofs, |cx| {
        scx_check::check(&out, cx, Scope::Full).unwrap()
    });
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{what}, {proofs:?}: {found:?}"
    );
    out
}

/// The edges rounded `fillet` in one blend under `proofs`, on the joined body or, with
/// `net`, on its NURBS twin (every face its exact NURBS image): built and Full-clean.
fn rounded_on(b: &Placed, fillet: f64, top: bool, proofs: Proofs, net: bool) -> Brep {
    let mut body = joined(b, proofs);
    if net {
        body = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    }
    let asks = [BlendAsk {
        edges: edges(&body, b, top),
        size: Size::Radius(mm(fillet)),
        section: Section::Circle,
    }];
    let what = format!("w {} turned {} net {net}", b.w, b.turn);
    blended(&body, &asks, proofs, &what)
}

fn rounded(b: &Placed, fillet: f64, top: bool, proofs: Proofs) -> Brep {
    rounded_on(b, fillet, top, proofs, false)
}

/// A build and the truth agree within the resolution (1e-5) over the rounds' faces, twice
/// (the build's faces and the truth's may each lie it off): `area` bounds the rounds' area.
/// The physical ceiling; [`near`] is the tighter check each form meets.
fn same_solid(v: f64, truth: f64, area: f64) {
    let within = 2.0 * 1e-5 * area;
    assert!(
        (v - truth).abs() <= within,
        "{v} vs {truth} (within {within})"
    );
}

/// The analytic build's error: its faces are the closed forms, so only the volume
/// integral's and the canal faces' traced spines are off (2.1e-7 at the 6 mm box, 1.5e-6 at
/// the 10 mm one): within 1e-9 of the volume.
const ANALYTIC: f64 = 1e-9;

/// The NURBS twin's error: the rounds are traced on the sphere's rational image (1.2e-5 at
/// the 6 mm box): within 1e-8 of the volume.
const NET: f64 = 1e-8;

fn near(v: f64, truth: f64, share: f64, what: &str) {
    let within = share * truth;
    assert!(
        (v - truth).abs() <= within,
        "{what}: {v} vs {truth} (within {within})"
    );
}

/// Brett's point: the 6 mm box, rise 3, sink 1, every edge rounded 1. At turn 0 the seam
/// crosses a face's middle; at 45 degrees it runs through an upright edge, where the pin
/// leaves the corner a sharp notch (4302.304999884272) and scx refused (`blend_end_faces`).
/// The rounds' area: the junction's 28.0, the uprights' 12.9, the top's 25.1 and 6.3, under 80.
#[test]
fn every_edge_of_a_box_on_a_sphere_rounds_to_the_rolling_ball() {
    for turn in [0.0, std::f64::consts::FRAC_PI_4] {
        let b = Placed {
            w: 6.0,
            rise: 3.0,
            sink: 1.0,
            turn,
        };
        for (net, share, proofs) in [
            (false, ANALYTIC, Proofs::Prove),
            (false, ANALYTIC, Proofs::Sample),
            (true, NET, Proofs::Sample),
        ] {
            {
                let out = rounded_on(&b, 1.0, true, proofs, net);
                let v = vol(&out);
                same_solid(v, TRUTH_6, 80.0);
                near(
                    v,
                    TRUTH_6,
                    share,
                    &format!("turned {turn} net {net} {proofs:?}"),
                );
            }
        }
    }
}

/// The 10 mm box, rise 5, sink 2, its junction and upright edges rounded 3 (point
/// `edges_both`; the pin 4742.171148, its corner patches too full), and with its top edges
/// too (`edges_all`; the pin 4682.994150). The rounds' area is under 300 (each three times
/// the 6 mm box's scaled by 3 squared, at most).
#[test]
fn a_box_on_a_sphere_with_its_junction_and_upright_edges_rounded_3() {
    let b = Placed {
        w: 10.0,
        rise: 5.0,
        sink: 2.0,
        turn: 0.0,
    };
    for (top, truth) in [(false, 4_734.264_041_870_8), (true, 4_675.087_043_517_72)] {
        let v = vol(&rounded(&b, 3.0, top, Proofs::Sample));
        same_solid(v, truth, 300.0);
        near(v, truth, ANALYTIC, &format!("top {top}"));
    }
}

/// Every point of the rounds about the box's corners (the 6 mm box turned 45 degrees, the
/// sphere's seam through one upright edge, where the pin leaves a notch) has
/// its ball: `p + n` (the radius 1 along the face's normal, out of the material) lies at
/// `R + 1` from the sphere's centre and either at 2 from the upright round's axis (the ball
/// rolling round the upright round) or at 1 off a side's plane (rolling on the side). Read
/// at the faces' edges and between them, in each face's own parameters; both forms.
#[test]
fn the_seam_corner_s_junction_rolls_at_its_radius() {
    use scx_brep::EdgeShape;
    use scx_nurbs::Approach;
    use scx_surface::Surface;
    let b = Placed {
        w: 6.0,
        rise: 3.0,
        sink: 1.0,
        turn: std::f64::consts::FRAC_PI_4,
    };
    let hd = fmath::hypot(b.w, b.w) / 2.0;
    // the four corners, each along (cos a, sin a), its sides' normals 45 degrees either way
    let corners: Vec<(f64, f64)> = (0..4)
        .map(|k| fmath::sin_cos(f64::from(k) * std::f64::consts::FRAC_PI_2))
        .map(|(sn, cs)| (cs, sn))
        .collect();
    let k = std::f64::consts::FRAC_1_SQRT_2;
    let side = |c: Point3, (ux, uy): (f64, f64)| -> f64 {
        [
            (ux * k - uy * k, ux * k + uy * k),
            (ux * k + uy * k, uy * k - ux * k),
        ]
        .iter()
        .map(|&(nx, ny)| ((nx * c.x + ny * c.y - b.w / 2.0) - 1.0).abs())
        .fold(f64::INFINITY, f64::min)
    };
    for net in [false, true] {
        let out = rounded_on(&b, 1.0, true, Proofs::Sample, net);
        let mut read = 0;
        for f in out.faces() {
            let s = f.surface();
            if matches!(
                s,
                Surface::Plane(_) | Surface::Cylinder(_) | Surface::Sphere(_)
            ) {
                continue;
            }
            let pts: Vec<Point3> = f
                .uses()
                .flat_map(|u| match u.edge().shape() {
                    EdgeShape::Curve { curve, interval } => (0..=6)
                        .map(|i| curve.point(interval.evaluate(f64::from(i) / 6.0)))
                        .collect::<Vec<_>>(),
                    EdgeShape::Collapsed => Vec::new(),
                })
                .collect();
            // the junction's rounds within reach of the corner, below the top's rounds
            let Some(&u) = corners.iter().find(|&&(ux, uy)| {
                pts.iter()
                    .all(|p| fmath::hypot(p.x - hd * ux, p.y - hd * uy) < 3.0 && p.z < R + 1.0)
            }) else {
                continue;
            };
            let axis = (
                (hd - std::f64::consts::SQRT_2) * u.0,
                (hd - std::f64::consts::SQRT_2) * u.1,
            );
            let foot = |p: Point3| {
                s.invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                    .unwrap()
                    .into_foot()
                    .at
            };
            let uvs: Vec<_> = pts.iter().map(|&p| foot(p)).collect();
            let n = uvs.len();
            let inner = (0..n).map(|i| {
                let (a, c) = (uvs[i], uvs[(i + n / 2) % n]);
                scx_num::vector2d::Point2::new((a.x + c.x) / 2.0, (a.y + c.y) / 2.0)
            });
            for uv in uvs.clone().into_iter().chain(inner) {
                let p = s.point(uv);
                let nv = s.normal(uv, [Approach::Above; 2]).unwrap().as_vec();
                let c = [p + nv, p - nv]
                    .into_iter()
                    .min_by(|x, y| {
                        let d = |q: &Point3| (q.to_vec().length() - (R + 1.0)).abs();
                        d(x).total_cmp(&d(y))
                    })
                    .unwrap();
                let on_sphere = (c.to_vec().length() - (R + 1.0)).abs();
                let round = (fmath::hypot(c.x - axis.0, c.y - axis.1) - 2.0).abs();
                assert!(
                    on_sphere < 1e-7 && round.min(side(c, u)) < 1e-7,
                    "net {net}: the ball at {p:?} off by {on_sphere:e} (sphere), \
                     {round:e} (upright round), {:e} (side)",
                    side(c, u)
                );
                read += 1;
            }
        }
        assert!(read > 40, "net {net}: {read} points read");
    }
}

/// The junction asked in two radii (1 on the sides facing +x, 0.8 on the others) with the
/// upright edges 1: the corners between the two radii have no one ball to roll, so the rolled
/// passes are not taken there; the blend answers the same whichever ask comes first.
#[test]
fn a_junction_of_two_radii_answers_alike_in_either_order() {
    let b = Placed {
        w: 6.0,
        rise: 3.0,
        sink: 1.0,
        turn: 0.0,
    };
    let body = joined(&b, Proofs::Sample);
    let all = edges(&body, &b, false);
    let junction = |e: EdgeId| {
        let edge = body.edge(e).unwrap();
        edge.ends()
            .iter()
            .any(|&v| body.vertex(v).unwrap().point().z < R)
            && edge
                .ends()
                .iter()
                .all(|&v| body.vertex(v).unwrap().point().z < R)
    };
    let (low, upright): (Vec<EdgeId>, Vec<EdgeId>) = all.into_iter().partition(|&e| junction(e));
    let mid_x = |e: EdgeId| {
        let edge = body.edge(e).unwrap();
        edge.ends()
            .iter()
            .map(|&v| body.vertex(v).unwrap().point().x)
            .sum::<f64>()
    };
    let (one, other): (Vec<EdgeId>, Vec<EdgeId>) = low.into_iter().partition(|&e| mid_x(e) > 0.0);
    let ask = |edges: Vec<EdgeId>, r: f64| BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let answer = |asks: &[BlendAsk]| {
        with_cx(Proofs::Sample, |cx| {
            blend_with(&body, asks, &BlendOptions::default(), cx)
                .map(|o| vol(&o.done.body))
                .map_err(|e| e.to_string())
        })
    };
    let a = answer(&[
        ask(one.clone(), 1.0),
        ask(other.clone(), 0.8),
        ask(upright.clone(), 1.0),
    ]);
    let z = answer(&[ask(upright, 1.0), ask(other, 0.8), ask(one, 1.0)]);
    match (&a, &z) {
        (Ok(x), Ok(y)) => assert!((x - y).abs() < 1e-9 * x, "{x} vs {y}"),
        (Err(x), Err(y)) => assert_eq!(x, y),
        _ => panic!("{a:?} vs {z:?}"),
    }
}

/// A hair off the seam corner's turn the seam crosses a side's junction edge inside the
/// upright round's setback, leaving a short link there the round would swallow whole: the
/// rolled passes are not taken; the blend answers the same under either proof.
#[test]
fn a_short_seam_link_inside_the_setback_answers_alike() {
    let b = Placed {
        w: 6.0,
        rise: 3.0,
        sink: 1.0,
        turn: std::f64::consts::FRAC_PI_4 - 1e-3,
    };
    let answer = |proofs: Proofs| {
        let body = joined(&b, proofs);
        let asks = [BlendAsk {
            edges: edges(&body, &b, true),
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        }];
        with_cx(proofs, |cx| {
            blend_with(&body, &asks, &BlendOptions::default(), cx).map(|o| vol(&o.done.body))
        })
    };
    let (p, s) = (answer(Proofs::Prove), answer(Proofs::Sample));
    // both refuse, alike, and as a refusal of the geometry asked (the one pass's overflow
    // of a chain of more than one edge, row BL16), never scx's own defect
    let (
        Err(
            pe @ InsertError::Unrolled {
                why: RollWhy::Chain,
                ..
            },
        ),
        Err(
            se @ InsertError::Unrolled {
                why: RollWhy::Chain,
                ..
            },
        ),
    ) = (&p, &s)
    else {
        panic!("not both the chain's refusal: {p:?} / {s:?}");
    };
    assert_eq!(format!("{pe:?}"), format!("{se:?}"));
    assert_ne!(pe.kind(), ErrorKind::Defect, "{pe:?}");
}

/// Brett's point's NURBS twin rounded with geometry promotion disabled (row `PF6194`): no
/// NURBS edge reads as a line nor NURBS face as a plane, so the corners stay on the one pass.
/// The one pass is not the truth on the twin (row `PF6099`, open): at turn 0 it builds
/// 4302.153948, 0.0999 (2.3e-5 of it) over the truth, and at 45 degrees it refuses (the
/// seam's chain unsettled, `Overflow`). Recorded so a fix of `PF6099` shows here.
#[test]
fn the_twin_with_promotion_disabled_keeps_the_one_pass() {
    for turn in [0.0, std::f64::consts::FRAC_PI_4] {
        let b = Placed {
            w: 6.0,
            rise: 3.0,
            sink: 1.0,
            turn,
        };
        let body = scx_bodyq::nurbs_twin(&joined(&b, Proofs::Sample), &[])
            .unwrap()
            .body;
        let asks = [BlendAsk {
            edges: edges(&body, &b, true),
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        }];
        let got = with_cx_on(Proofs::Sample, false, |cx| {
            blend_with(&body, &asks, &BlendOptions::default(), cx).map(|o| o.done.body)
        });
        if turn == 0.0 {
            let out = got.unwrap_or_else(|e| panic!("turn 0 refused: {e}"));
            let found = with_cx_on(Proofs::Sample, false, |cx| {
                scx_check::check(&out, cx, Scope::Full).unwrap()
            });
            assert!(
                found.list.is_empty() && found.undecided.is_empty(),
                "{found:?}"
            );
            near(vol(&out), TRUTH_6, 1e-4, "turn 0, promotion disabled");
        } else {
            let Err(e @ InsertError::Overflow(_)) = &got else {
                panic!("turn 45 not the one pass's overflow: {got:?}");
            };
            assert_ne!(e.kind(), ErrorKind::Defect, "{e:?}");
        }
    }
}
