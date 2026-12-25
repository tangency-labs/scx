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

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::Scope;
use scx_make::{block, cylinder, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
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

/// The case lab's box: `w` along its own x and `d` along its own y, its bottom `sink` below
/// the junction's lowest point, its top `rise` above the sphere's, turned by `turn` radians
/// about z.
struct Placed {
    w: f64,
    d: f64,
    rise: f64,
    sink: f64,
    turn: f64,
}

/// The sphere united with the box.
fn joined(b: &Placed, proofs: Proofs) -> Brep {
    with_cx(proofs, |cx| {
        let ball = sphere(&Frame::WORLD, mm(R), cx).unwrap().body;
        let hd = fmath::hypot(b.w, b.d) / 2.0;
        let bottom = (R * R - hd * hd).sqrt() - b.sink;
        let top = R + b.rise;
        let (s, c) = fmath::sin_cos(b.turn);
        // the box's own corner (-w/2, -d/2), turned
        let at = Point3::new(
            -0.5 * b.w * c + 0.5 * b.d * s,
            -0.5 * b.w * s - 0.5 * b.d * c,
            bottom,
        );
        let f = Frame::new(at, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
        let block = block(&f, [mm(b.w), mm(b.d), mm(top - bottom)], cx)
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
    let what = format!("w {} d {} turned {} net {net}", b.w, b.d, b.turn);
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
            d: 6.0,
            rise: 3.0,
            sink: 1.0,
            turn,
        };
        for (net, share, proofs) in [
            (false, ANALYTIC, Proofs::Prove),
            (false, ANALYTIC, Proofs::Sample),
            (true, NET, Proofs::Sample),
            (true, NET, Proofs::Prove),
        ] {
            // the Prove twin at 45 degrees builds, but the check leaves the balls about the
            // junction round's corners open there and its pairs undecided: row PF6275's rest
            if !(net && matches!(proofs, Proofs::Prove) && turn != 0.0) {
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
        d: 10.0,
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
        d: 6.0,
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
        d: 6.0,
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

/// A hair off the seam corner's turn (row `PF6274`, Brett's design a hair off 45 degrees) the
/// seam crosses a side's junction edge inside the upright round's setback, leaving a short
/// link there (6e-3 mm) that the round swallows whole. The seam's vertex is no feature of the
/// solid: the pair edge is read on through it to the next corner, so the rolled passes are
/// taken and the solid is the seam corner's own (the truth does not depend on the turn),
/// either side of the turn, under both proofs: the same 26 faces, 55 edges and 30 vertices as at
/// the turn. The seam parts no round (row `PF7073`; before it the corner's round was two faces
/// where the seam's foot is, 27, 57, 31 at the turn and 27, 58, 32 off it). The pin refuses it
/// (`TooLarge`, bug:pin-sphere-box-mixed-corner-not-rolled). The NURBS twin is not yet built
/// there (the second pass's rib on the rational sphere, `RibNeedsGeneral`, with promotion or
/// without, row `PF6099`).
#[test]
fn a_short_seam_link_inside_the_setback_rolls_as_at_the_turn() {
    let placed = |turn: f64| Placed {
        w: 6.0,
        d: 6.0,
        rise: 3.0,
        sink: 1.0,
        turn,
    };
    let at_turn = rounded(
        &placed(std::f64::consts::FRAC_PI_4),
        1.0,
        true,
        Proofs::Sample,
    );
    let count = |b: &Brep| (b.faces().count(), b.edges().count(), b.vertices().count());
    assert_eq!(count(&at_turn), (26, 55, 30));
    for off in [-1e-3, 1e-3] {
        let b = placed(std::f64::consts::FRAC_PI_4 + off);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let out = rounded(&b, 1.0, true, proofs);
            let v = vol(&out);
            let what = format!("off {off} {proofs:?}");
            same_solid(v, TRUTH_6, 80.0);
            near(v, TRUTH_6, ANALYTIC, &what);
            // the turn's own: the seam's foot parts no round and no rail
            assert_eq!(count(&out), (26, 55, 30), "{what}");
        }
    }
}

/// [`a_short_seam_link_inside_the_setback_rolls_as_at_the_turn`] with each edge its own ask
/// (row `PF6274`, t2 1221zzRX), picked in the body's order and reversed, a hair either side of
/// the turn, under both proofs. Where the run's surviving piece is another edge's ask than the
/// pair edge the bridge arc is named by, each made face still names an edge of its own ask and
/// a plan chain holding that edge (the first pass's swallowed short link once named the arc's
/// faces by the piece's ask). The faces, edges and vertices are the turn's own (26, 55, 30: the
/// seam's foot parts no round, row `PF7073`); the volume
/// the truth's; the swallowed link is rounded with its run, so no pick is said not honoured.
/// The same for `PF6331`'s oblong box at 45 degrees, rounded 3 (its seam inside the setback;
/// [`an_oblong_box_s_seam_inside_the_setback_rolls_to_the_truth`], 26, 55, 30).
#[test]
fn per_edge_asks_with_a_seam_link_in_the_setback_name_their_own_edges() {
    use scx_brep::op::WarningKind;
    let quarter = std::f64::consts::FRAC_PI_4;
    let square = |off: f64| Placed {
        w: 6.0,
        d: 6.0,
        rise: 3.0,
        sink: 1.0,
        turn: quarter + off,
    };
    let oblong = Placed {
        w: 13.0,
        d: 10.0,
        rise: 5.0,
        sink: 2.0,
        turn: quarter,
    };
    let cases = [
        (square(-1e-3), 1.0, TRUTH_6),
        (square(1e-3), 1.0, TRUTH_6),
        (oblong, 3.0, 4_875.831_431_947_879),
    ];
    for (b, radius, truth) in &cases {
        let off = format!("w {} d {} turn {}", b.w, b.d, b.turn);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let body = joined(b, proofs);
            let picked = edges(&body, b, true);
            for reversed in [false, true] {
                let mut picked = picked.clone();
                if reversed {
                    picked.reverse();
                }
                let asks: Vec<BlendAsk> = picked
                    .iter()
                    .map(|&e| BlendAsk {
                        edges: vec![e],
                        size: Size::Radius(mm(*radius)),
                        section: Section::Circle,
                    })
                    .collect();
                let what = format!("{off} {proofs:?} reversed {reversed}");
                let got = with_cx(proofs, |cx| {
                    blend_with(&body, &asks, &BlendOptions::default(), cx)
                        .unwrap_or_else(|e| panic!("{what}: {e}"))
                });
                let out = &got.done.body;
                let found = with_cx(proofs, |cx| scx_check::check(out, cx, Scope::Full).unwrap());
                assert!(
                    found.list.is_empty() && found.undecided.is_empty(),
                    "{what}: {found:?}"
                );
                near(vol(out), *truth, ANALYTIC, &what);
                assert_eq!(
                    (
                        out.faces().count(),
                        out.edges().count(),
                        out.vertices().count()
                    ),
                    (26, 55, 30),
                    "{what}"
                );
                let plan = scx_blend::plan(
                    &body,
                    &asks,
                    body.resolution().approx(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                assert!(!got.made.is_empty(), "{what}");
                for m in &got.made {
                    assert_eq!(
                        asks[m.ask()].edges,
                        vec![m.edge()],
                        "{what}: face {:?} names edge {:?} under ask {}",
                        m.face(),
                        m.edge(),
                        m.ask()
                    );
                    let chain = plan
                        .chains()
                        .get(m.chain())
                        .unwrap_or_else(|| panic!("{what}: face {:?} no chain", m.face()));
                    assert!(
                        chain.chain().links().iter().any(|l| l.covers(m.edge())),
                        "{what}: face {:?} chain {} lacks edge {:?}",
                        m.face(),
                        m.chain(),
                        m.edge()
                    );
                }
                let unhonoured: Vec<_> = got
                    .done
                    .report
                    .warnings
                    .iter()
                    .filter(|w| matches!(w.kind, WarningKind::PickNotHonoured { .. }))
                    .collect();
                assert!(unhonoured.is_empty(), "{what}: {unhonoured:?}");
            }
        }
    }
}

/// Row `PF6331` (Brett's case-lab report a5f7a74a, `sphere_box` point
/// `edges_all_seam_in_setback_wd`): a 13 x 10 box, rise 5, sink 2, turned 45 degrees, every
/// edge rounded 3. The box is not square, so at 45 degrees the seam misses the corner: it
/// crosses the -d side's junction edge 1.5 from the corner, inside the upright round's setback
/// (3), leaving a short link there. The corner rolls as `PF6274`'s does a hair off the turn.
/// Truth 4875.831431947879: the closing of the sphere and the opened box (the 10 mm box's
/// derivation with the sides' half-widths 6.5 and 5, Gauss-Legendre 24, 48 and 64 points
/// agreeing to 1e-12). Before `PF6274` scx refused (`blend_corner_solve`); the pin refuses
/// (`BlendFailed`, bug:pin-sphere-box-mixed-corner-not-rolled). 26 faces, 55 edges and 30
/// vertices, the smooth solid's own: the seam parts no round (row `PF7073`; 27, 58 and 32
/// before it).
#[test]
fn an_oblong_box_s_seam_inside_the_setback_rolls_to_the_truth() {
    const TRUTH: f64 = 4_875.831_431_947_879;
    let b = Placed {
        w: 13.0,
        d: 10.0,
        rise: 5.0,
        sink: 2.0,
        turn: std::f64::consts::FRAC_PI_4,
    };
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let out = rounded(&b, 3.0, true, proofs);
        let v = vol(&out);
        let what = format!("{proofs:?}");
        same_solid(v, TRUTH, 300.0);
        near(v, TRUTH, ANALYTIC, &what);
        assert_eq!(
            (
                out.faces().count(),
                out.edges().count(),
                out.vertices().count()
            ),
            (26, 55, 30),
            "{what}"
        );
    }
}

/// The NURBS twins rounded with geometry promotion disabled (row `PF6609`), under both proofs
/// against the analytic bodies' truths: Brett's 6 mm box at turn 0 and with the sphere's seam
/// through an upright edge, and the 10 mm box rounded 3, its top edges with the rest and left
/// sharp. The corner's route is read from the sides' points and normals, so no NURBS edge or
/// face has to read as a line or a plane. Until then the twins kept the one pass, whose corner
/// patches are tangent to their neighbours but no rounds of the asked radius: 4302.071379
/// (Prove, clean) and 4302.153948 (Sample) at turn 0, both refused at 45 degrees, and 1.45
/// and 1.86 over the 10 mm box's truths. Both proofs' bodies are Full-clean: until row
/// `PF6275` graded the bands' dropped runs by the balls that hold their images, Prove left up to
/// nine pairs a body undecided at the junction rounds' ends.
#[test]
fn the_twins_with_promotion_disabled_round_to_the_truth() {
    let small = |turn: f64| Placed {
        w: 6.0,
        d: 6.0,
        rise: 3.0,
        sink: 1.0,
        turn,
    };
    let big = || Placed {
        w: 10.0,
        d: 10.0,
        rise: 5.0,
        sink: 2.0,
        turn: 0.0,
    };
    for (b, r, top, truth, area) in [
        (small(0.0), 1.0, true, TRUTH_6, 80.0),
        (small(std::f64::consts::FRAC_PI_4), 1.0, true, TRUTH_6, 80.0),
        (big(), 3.0, true, 4_675.087_043_517_72, 300.0),
        (big(), 3.0, false, 4_734.264_041_870_8, 300.0),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("w {} turned {} top {top} {proofs:?}", b.w, b.turn);
            let body = scx_bodyq::nurbs_twin(&joined(&b, proofs), &[])
                .unwrap()
                .body;
            let asks = [BlendAsk {
                edges: edges(&body, &b, top),
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            }];
            let out = with_cx_on(proofs, false, |cx| {
                blend_with(&body, &asks, &BlendOptions::default(), cx)
                    .unwrap_or_else(|e| panic!("{what}: {e}"))
                    .done
                    .body
            });
            let found = with_cx_on(proofs, false, |cx| {
                scx_check::check(&out, cx, Scope::Full).unwrap()
            });
            assert!(found.list.is_empty(), "{what}: {found:?}");
            assert!(found.undecided.is_empty(), "{what}: {:?}", found.undecided);
            let v = vol(&out);
            same_solid(v, truth, area);
            near(v, truth, NET, &what);
        }
    }
}

/// The sphere of radius 50 united with a post 50 wide and deep to z 75, cut by a cylinder along z
/// about (`x`, 0) of radius `r`: `op` of the post and the cylinder.
fn post(x: f64, r: f64, op: BooleanOp) -> Brep {
    with_cx(Proofs::Sample, |cx| {
        let at =
            |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let ball = sphere(&Frame::WORLD, mm(50.0), cx).unwrap().body;
        let sides = [mm(50.0), mm(50.0), mm(75.0)];
        let square = block(&at(-25.0, -25.0, 0.0), sides, cx).unwrap().body;
        let round = cylinder(&at(x, 0.0, -10.0), mm(r), mm(100.0), cx)
            .unwrap()
            .body;
        let post = boolean(&square, &round, op, cx).unwrap().body;
        boolean(&ball, &post, BooleanOp::Union, cx).unwrap().body
    })
}

/// Rows `PF6099`, `PF6528`: a side need not be flat. The junction and the upright edges of a
/// post with cylindrical sides rounded 5: the upright rounds first, the junction's ball then
/// rolled round them, on the analytic body and its NURBS twin with promotion disabled. One side
/// bitten in, one bowed out, or the four corners cut by one cylinder coaxial with the sphere,
/// so eight upright edges, the four round sides on one surface (before, that analytic body kept
/// the one pass, 31.29 over the truth). Truth: the post's outline opened by the 5 mm disc
/// (lines, the cylinder's arcs, corner arcs tangent to both), the volume under the post over
/// it by Green's theorem and the junction round's band integrated between the ball's two
/// contacts along the outline, Gauss-Legendre at 20 and 32 points agreeing to 1e-12; the same
/// integral gives the square post's own truth. The bitten post's twin under Prove was refused
/// (`Folds`): the stations' planes fold at one edge's tightest bend, which the probe between their
/// crossings missed (row `PF8471`).
#[test]
fn a_post_with_curved_sides_rounds_to_the_rolling_ball() {
    for (what, x, r, op, truth) in [
        (
            "bitten",
            50.0,
            40.0,
            BooleanOp::Subtract,
            577_186.013_613_595,
        ),
        (
            "bowed",
            -20.0,
            40.0,
            BooleanOp::Intersect,
            584_252.368_959_491,
        ),
        ("coaxial", 0.0, 30.0, BooleanOp::Intersect, 592_887.619_376),
    ] {
        rounds_to(&post(x, r, op), 5.0, truth, UnderProve::Builds, what);
    }
}

/// What the NURBS twin does under Prove.
#[derive(Clone, Copy, PartialEq)]
enum UnderProve {
    Builds,
    /// Refused in the plane `y = 0`, where a station crosses a knot line of both walls at once
    /// (row `PF6964`). It was proved while the ball kept its own form: a proof owed, row `PF8864`.
    LinesMeet,
}

/// `analytic` and its NURBS twin, promotion disabled, with every edge but the top's (at z 75)
/// rounded `fillet`, under both proofs: Full-clean and within [`ANALYTIC`] of `truth`. The
/// twin under Prove does what `twin` says.
fn rounds_to(analytic: &Brep, fillet: f64, truth: f64, twin: UnderProve, what: &str) {
    let net = scx_bodyq::nurbs_twin(analytic, &[]).unwrap().body;
    for (body, name) in [(analytic, "analytic"), (&net, "net")] {
        let on_top = |v| (body.vertex(v).unwrap().point().z - 75.0).abs() < 1e-9;
        let edges: Vec<EdgeId> = body
            .edges()
            .filter(|e| {
                let f: Vec<_> = e.fins().map(|f| f.face).collect();
                f.len() == 2 && f[0] != f[1] && !e.ends().into_iter().all(on_top)
            })
            .map(scx_brep::Edge::id)
            .collect();
        let asks = [BlendAsk {
            edges,
            size: Size::Radius(mm(fillet)),
            section: Section::Circle,
        }];
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!("{what}, {name}, {proofs:?}");
            let got = with_cx_on(proofs, false, |cx| {
                blend_with(body, &asks, &BlendOptions::default(), cx).map(|x| x.done.body)
            });
            if name == "net" && proofs == Proofs::Prove && twin == UnderProve::LinesMeet {
                use scx_blend::{InsertError, PlanError, TraceError};
                use scx_surface::blend::RailError;
                let Err(InsertError::Plan(PlanError::Trace {
                    cause:
                        TraceError::Rail {
                            edge,
                            cause: RailError::KnotLine { t },
                        },
                    ..
                })) = got
                else {
                    panic!("{what}: {:?}", got.map(|b| vol(&b)));
                };
                let edge = body.edge(edge).unwrap();
                let scx_brep::EdgeShape::Curve { curve, .. } = edge.shape() else {
                    panic!("{what}: {:?}", edge.shape());
                };
                for t in t {
                    let at = curve.point(t);
                    assert!(at.y.abs() <= 1e-9, "{what}: {at:?}");
                }
                continue;
            }
            let out = got.unwrap_or_else(|e| panic!("{what}: {e}"));
            let found = with_cx_on(proofs, false, |cx| {
                scx_check::check(&out, cx, Scope::Full).unwrap()
            });
            assert!(
                found.list.is_empty() && found.undecided.is_empty(),
                "{what}: {found:?}"
            );
            near(vol(&out), truth, ANALYTIC, &what);
        }
    }
}

/// The bar 7.2 wide and 40 long whose ends are arcs of radius 6 through its corners, standing on
/// the sphere of radius 50 to z 75.
fn arc_ended_bar() -> Brep {
    with_cx(Proofs::Sample, |cx| {
        let at =
            |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let mut bar = block(&at(-15.2, -3.6, 0.0), [30.4, 7.2, 75.0].map(mm), cx)
            .unwrap()
            .body;
        for x in [-15.2, 15.2] {
            let round = cylinder(&at(x, 0.0, -10.0), mm(6.0), mm(100.0), cx)
                .unwrap()
                .body;
            let slab = block(&at(x - 10.0, -3.6, 0.0), [20.0, 7.2, 75.0].map(mm), cx)
                .unwrap()
                .body;
            let end = boolean(&slab, &round, BooleanOp::Intersect, cx)
                .unwrap()
                .body;
            bar = boolean(&bar, &end, BooleanOp::Union, cx).unwrap().body;
        }
        let ball = sphere(&Frame::WORLD, mm(50.0), cx).unwrap().body;
        boolean(&ball, &bar, BooleanOp::Union, cx).unwrap().body
    })
}

/// Row `PF6494`: a bar 7.2 wide and 40 long whose ends are arcs of radius 6 through its corners,
/// standing on the sphere of radius 50, its junction and upright edges rounded 2. Along a flat
/// side the ball of an upright round leaves the end's arc 1.13 from the corner, but touches the
/// arc's cylinder again 8.5 on, where that cylinder lies inside the bar: at no one place is it
/// clear of both ends' cylinders, though each round leaves some 37 of the side. The upright
/// rounds go first there as on any post. Truth: as
/// [`a_post_with_curved_sides_rounds_to_the_rolling_ball`]'s, agreeing to 1e-15 at 20, 32 and 48
/// points; the same integral gives the 10 mm square box's own truth.
#[test]
fn a_bar_with_arc_ends_rounds_to_the_rolling_ball() {
    let bar = arc_ended_bar();
    rounds_to(
        &bar,
        2.0,
        531_584.805_774_23,
        UnderProve::LinesMeet,
        "arc-ended bar",
    );
}

/// Row `PF6494`: a ball of radius 6.5 is wider than the bar's ends, arcs of radius 6: it cannot
/// roll inside them, so the upright edges have no round of it and the blend refuses, on the
/// analytic body and on its NURBS twin alike, at an upright edge. (Read by the tangent plane at
/// the end's own edge the twin's net said there was room for it.)
#[test]
fn a_ball_wider_than_the_bar_s_arc_ends_refuses_in_either_form() {
    let bar = arc_ended_bar();
    let net = scx_bodyq::nurbs_twin(&bar, &[]).unwrap().body;
    for (body, name) in [(&bar, "analytic"), (&net, "net")] {
        let ends = |e: &scx_brep::Edge| e.ends().map(|v| body.vertex(v).unwrap().point());
        let upright = |e: &scx_brep::Edge| {
            let [a, b] = ends(e);
            (a - b).cross(Vec3::Z).length() < 1e-9
        };
        let edges: Vec<EdgeId> = body
            .edges()
            .filter(|e| {
                let f: Vec<_> = e.fins().map(|f| f.face).collect();
                f.len() == 2 && f[0] != f[1] && !ends(e).iter().all(|p| (p.z - 75.0).abs() < 1e-9)
            })
            .map(scx_brep::Edge::id)
            .collect();
        let asks = [BlendAsk {
            edges,
            size: Size::Radius(mm(6.5)),
            section: Section::Circle,
        }];
        let said = with_cx_on(Proofs::Sample, false, |cx| {
            blend_with(body, &asks, &BlendOptions::default(), cx).map(|_| ())
        });
        match said {
            Err(scx_blend::InsertError::TooLarge { edge, .. }) => {
                assert!(upright(&body.edge(edge).unwrap()), "{name}: {edge:?}");
            }
            other => panic!("{name}: {other:?}"),
        }
    }
}

/// The post 10 by 12 by 20 standing on a slab, its corner at the origin and its foot at z 0, its
/// side `x = 0` stored as a net: flat over the whole face, and from the foot down the parabola
/// `x = z^2 / 4`, which bends into the post's own half-space.
fn post_with_a_side_that_bends_below_its_foot() -> Brep {
    use scx_num::vector2d::Point2;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Surface;
    let body = with_cx(Proofs::Sample, |cx| {
        let at =
            |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let post = block(&at(0.0, 0.0, -2.0), [10.0, 12.0, 22.0].map(mm), cx).unwrap();
        let slab = block(&at(-15.0, -15.0, -5.0), [40.0, 42.0, 5.0].map(mm), cx).unwrap();
        boolean(&slab.body, &post.body, BooleanOp::Union, cx)
            .unwrap()
            .body
    });
    let on_side = |f: &scx_brep::Face| {
        f.loops()
            .flat_map(scx_brep::Loop::uses)
            .all(|u| u.start().point().x.abs() < 1e-9)
    };
    let face = body.faces().find(on_side).unwrap();
    // the plane's parameters are lengths, so the net keeps the face's parameter curves
    let own = face.surface().clone();
    let o = own.point(Point2::ORIGIN);
    let unit = [Point2::new(1.0, 0.0), Point2::new(0.0, 1.0)].map(|p| own.point(p) - o);
    let tall_axis = usize::from(unit[1].z.abs() > 0.5);
    let (dz, dy) = (unit[tall_axis].z, unit[1 - tall_axis].y);
    assert!((dz.abs() - 1.0).abs() < 1e-12 && (dy.abs() - 1.0).abs() < 1e-12);
    let mut ups =
        [(-10.0, 25.0), (-5.0, 0.0), (10.0, 0.0), (20.0, 0.0)].map(|(z, x)| ((z - o.z) / dz, x, z));
    ups.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut outs = [0.0, 12.0].map(|y| ((y - o.y) / dy, y));
    outs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (first, last, foot) = (ups[0].0, ups[3].0, (0.0 - o.z) / dz);
    let tall = KnotVector::new(2, vec![first, first, first, foot, last, last, last]).unwrap();
    let [a, b] = outs.map(|o| o.0);
    let wide = KnotVector::new(1, vec![a, a, b, b]).unwrap();
    let net = if tall_axis == 0 {
        let points = (ups.iter())
            .flat_map(|&(_, x, z)| outs.map(|(_, y)| [x, y, z]))
            .collect();
        NurbsSurface::new(tall, wide, Net::new(4, 2, points).unwrap(), None)
    } else {
        let points = (outs.iter())
            .flat_map(|&(_, y)| ups.iter().map(move |&(_, x, z)| [x, y, z]))
            .collect();
        NurbsSurface::new(wide, tall, Net::new(2, 4, points).unwrap(), None)
    };
    let mut draft = body.edit();
    draft.face_mut(face.id()).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(net.unwrap()));
    draft
        .finish(&Document::with_resolution(body.resolution()))
        .unwrap()
        .0
}

/// Rows `PF6494`, `PF7008`: a whole blend of a post one of whose sides is a net flat over its face
/// that bends just past its foot. The upright rounds run down to the foot on that net, and the
/// foot's round takes their last `r`, so the net's bend is nowhere on the result: it is the plain
/// post's. Radius 1.5 is inside the parabola's own radius at its tip, 2, and 3 outside it, where
/// the upright ball meets the bend before the foot (at 3.25 along it, not 3).
/// Truth: the post on its slab, each upright round taking `(1 - pi/4) r^2` off the outline, and
/// the foot's cove, the same section along the straight stretches and turned about the uprights'
/// axes at the corners, `2 pi ((R + r) (1 - pi/4) r^2 - r^3 / 6)` over the four with `R = r`.
/// Built: under Prove at 1.5, and under Sample at 3 with geometry promotion. The other cases are
/// refused at the first upright on the net, in the first pass, whose rounds end on the slab where
/// the net has bent: under Prove the march stops on the net's knot line at the foot; under Sample
/// the round's end has no cut, or its overflow no roll. The solid exists, so those refusals are
/// open (row `PF7076`); each is held to its own cause and edge, and a case that comes to build is held to
/// the truth.
#[test]
fn a_post_with_a_side_that_bends_below_its_foot_rounds_as_the_plain_post_or_is_refused() {
    use scx_blend::{InsertError, PlanError, TraceError};
    let body = post_with_a_side_that_bends_below_its_foot();
    let ends = |e: EdgeId| {
        let e = body.edge(e).unwrap();
        e.ends().map(|v| body.vertex(v).unwrap().point())
    };
    let on_post = |p: &Point3| {
        (p.x.abs() < 1e-9 || (p.x - 10.0).abs() < 1e-9)
            && (p.y.abs() < 1e-9 || (p.y - 12.0).abs() < 1e-9)
    };
    // the foot and the uprights: every edge of the post but the top's
    let edges: Vec<EdgeId> = (body.edges().map(scx_brep::Edge::id))
        .filter(|&e| {
            let p = ends(e);
            p.iter().all(on_post) && !p.iter().all(|p| (p.z - 20.0).abs() < 1e-9)
        })
        .collect();
    assert_eq!(edges.len(), 8);
    let on_net = |e: EdgeId| ends(e).iter().all(|p| p.x.abs() < 1e-9);
    let mut built = Vec::new();
    for r in [1.5_f64, 3.0] {
        let corner = (1.0 - core::f64::consts::FRAC_PI_4) * r * r;
        let straight = 2.0 * (10.0 + 12.0) - 8.0 * r;
        let turned = core::f64::consts::TAU * (2.0 * r * corner - r * r * r / 6.0);
        let truth =
            40.0 * 42.0 * 5.0 + (10.0 * 12.0 - 4.0 * corner) * 20.0 + corner * straight + turned;
        for (proofs, promotes) in [
            (Proofs::Prove, false),
            (Proofs::Prove, true),
            (Proofs::Sample, false),
            (Proofs::Sample, true),
        ] {
            let what = format!("radius {r}, {proofs:?}, promotion {promotes}");
            let asks = [BlendAsk {
                edges: edges.clone(),
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            }];
            let got = with_cx_on(proofs, promotes, |cx| {
                blend_with(&body, &asks, &BlendOptions::default(), cx).map(|b| b.done.body)
            });
            let out = match got {
                Ok(out) => out,
                Err(InsertError::Plan(PlanError::Trace {
                    cause: TraceError::Rail { edge, .. },
                    ..
                })) if r > 2.0 && proofs == Proofs::Prove => {
                    assert!(on_net(edge), "{what}: {edge:?}");
                    continue;
                }
                Err(InsertError::Geom {
                    cause: scx_blend::GeomError::RibNeedsGeneral { edge, .. },
                    ..
                }) if r < 2.0 && proofs == Proofs::Sample => {
                    assert!(on_net(edge), "{what}: {edge:?}");
                    continue;
                }
                Err(InsertError::Unrolled { .. })
                    if r > 2.0 && proofs == Proofs::Sample && !promotes =>
                {
                    continue;
                }
                Err(e) => panic!("{what}: {e}"),
            };
            let found = with_cx_on(proofs, promotes, |cx| {
                scx_check::check(&out, cx, Scope::Full).unwrap()
            });
            assert!(
                found.list.is_empty() && found.undecided.is_empty(),
                "{what}: {found:?}"
            );
            assert_eq!(out.faces().count(), 23, "{what}");
            near(vol(&out), truth, ANALYTIC, &what);
            built.push((r > 2.0, proofs == Proofs::Prove, promotes));
        }
    }
    for case in [
        (false, true, false),
        (false, true, true),
        (true, false, true),
    ] {
        assert!(built.contains(&case), "no longer built: {case:?}");
    }
}

/// Every use's pcurve on its face against its edge at 33 parameters: how far off at most.
fn worst_pcurve(b: &Brep) -> f64 {
    use scx_brep::{EdgeShape, UseGeom};
    let mut worst = 0.0_f64;
    for f in b.faces() {
        for u in f.uses() {
            let (UseGeom::Pcurve { curve: pc, .. }, EdgeShape::Curve { curve, interval }) =
                (u.geom(), u.edge().shape())
            else {
                continue;
            };
            for k in 0..=32 {
                let t = interval.evaluate(f64::from(k) / 32.0);
                worst = worst.max((f.surface().point(pc.point(t)) - curve.point(t)).length());
            }
        }
    }
    worst
}

/// Rows `PF6838` and `PF6613`: the NURBS twins of boxes whose foot the sphere's seam meets
/// beside a corner, inside the setback of the upright edge's round: the 6 mm box a hair off 45
/// degrees, either side, and a 13 by 10 one turned 45, rounded 3. The upright round's end on
/// the sphere's net crosses the net's own seam and is cut on each side of it, the seam ending
/// on the cut. Each is held to the analytic body's truth, and every pcurve to its edge (row
/// `PF7289`: the junction rail's was 0.0155 mm off past the seam of the 13 by 10 box).
#[test]
fn a_net_s_seam_beside_a_box_corner_inside_the_setback_is_crossed_by_the_round() {
    let quarter = std::f64::consts::FRAC_PI_4;
    let square = |off: f64| Placed {
        w: 6.0,
        d: 6.0,
        rise: 3.0,
        sink: 1.0,
        turn: quarter + off,
    };
    let oblong = Placed {
        w: 13.0,
        d: 10.0,
        rise: 5.0,
        sink: 2.0,
        turn: quarter,
    };
    // the most faces under Prove and Sample: the body has 26, its 6 faces, 12 edges' rounds and 8
    // corners, where the seam parts no round (row `PF7073`). A strip of a junction
    // round beside the seam's corner is a face of its own yet, under Sample at a turn past 45
    // degrees and on the oblong box (row `PF7118`); a later join may take it
    let mut wrong = Vec::new();
    for (b, r, truth, most) in [
        (square(-1e-3), 1.0, TRUTH_6, [31, 27]),
        (square(1e-3), 1.0, TRUTH_6, [31, 28]),
        (oblong, 3.0, 4_875.831_431_947_879, [29, 28]),
    ] {
        for (proofs, most) in [Proofs::Prove, Proofs::Sample].into_iter().zip(most) {
            let what = format!("w {} turned {} {proofs:?}", b.w, b.turn);
            let body = scx_bodyq::nurbs_twin(&joined(&b, proofs), &[])
                .unwrap()
                .body;
            let asks = [BlendAsk {
                edges: edges(&body, &b, true),
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            }];
            let got = with_cx_on(proofs, false, |cx| {
                blend_with(&body, &asks, &BlendOptions::default(), cx).map(|o| {
                    let out = o.done.body;
                    let found = scx_check::check(&out, cx, Scope::Full).unwrap();
                    (out, found)
                })
            });
            let (out, found) = match got {
                Ok(o) => o,
                Err(e) => {
                    wrong.push(format!("{what}: refused {e:?}"));
                    continue;
                }
            };
            let (off, far) = (vol(&out) - truth, worst_pcurve(&out));
            let faces = out.faces().count();
            if off.abs() > NET * truth
                || far > 1e-5
                || !found.list.is_empty()
                || !found.undecided.is_empty()
                || !(26..=most).contains(&faces)
            {
                wrong.push(format!(
                    "{what}: off {off:.2e} pcurve {far:.2e} faces {faces} {:?} {:?}",
                    found.list, found.undecided
                ));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
