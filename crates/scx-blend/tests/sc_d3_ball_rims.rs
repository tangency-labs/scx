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
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, EdgeId, EdgeShape, FinishCause, GeometryCause, UseGeom};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{
    block, chain, chamfer, cut, cylinder, edge_at, frame, mm, refused, rel, round, sound, union,
    vol, with_cx,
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
/// (`PolesMadePoints`, row `PF7505`). With geometry promotion disabled the chamfer rolls on the net
/// itself, its sheet trimmed at the side (row `PF8635`), within 1e-6 of the volume it takes off.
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
        for (form, b, promoted, as_net) in [
            ("analytic", &plain, true, false),
            ("analytic", &plain, false, false),
            ("NURBS", &twin, true, false),
            ("NURBS", &twin, false, true),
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
            let said = usize::from(rounded && form == "NURBS" && !as_net);
            assert_eq!(made.len(), said, "{case}: {made:?}");
            assert!(
                made.iter().all(|&by| by > 0.0 && by < 1e-12),
                "{case}: {made:?}"
            );
            let after = done.body;
            sound(&case, &after);
            let taken = vol(b) - vol(&after);
            // the net's own rim is one closed edge, its chamfer a sampled ring (row PF8635)
            let within = if as_net { 1e-6 * want } else { 1e-6 };
            assert!((taken - want).abs() < within, "{case}: {taken}, not {want}");
            if as_net {
                continue;
            }
            // the pocket is the ball itself in both, put there on the twin
            let ball = after.faces().any(
                |f| matches!(f.surface(), Surface::Sphere(s) if (s.radius().mm() - r).abs() < 1e-6),
            );
            assert!(ball, "{case}: the pocket is no sphere");
        }
    }
}

/// The chamfer 2 of the pocket's rim on the NURBS twin of `plain`, the net kept (geometry
/// promotion off), its rim one closed edge on the circle `r` about `[x, y]` at height `z`, cut in
/// two at a vertex with `split`.
fn on_the_net(
    plain: &Brep,
    [x, y, z]: [f64; 3],
    (r, d): (f64, f64),
    split: bool,
) -> (Brep, Result<Brep, InsertError>) {
    let mut b = scx_bodyq::nurbs_twin(plain, &[]).unwrap().body;
    let rim = |b: &Brep| -> Vec<EdgeId> {
        b.edges()
            .filter(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                [0.0, 0.37, 0.8].into_iter().all(|k| {
                    let q = curve.point(interval.min() + k * interval.length());
                    (fmath::hypot(q.x - x, q.y - y) - r).abs() < 1e-7 && (q.z - z).abs() < 1e-7
                })
            })
            .map(scx_brep::Edge::id)
            .collect()
    };
    assert_eq!(rim(&b).len(), 1, "the rim is one edge");
    if split {
        let e = rim(&b)[0];
        let EdgeShape::Curve { interval, .. } = b.edge(e).unwrap().shape() else {
            panic!("the rim has no curve");
        };
        let mut draft = b.edit();
        draft.split_edge(e, interval.mid()).unwrap();
        b = draft.finish(&scx_brep::Document::default()).unwrap().0;
        assert_eq!(rim(&b).len(), 2, "the rim is two edges");
    }
    let doc = scx_brep::Document::default();
    let settings = Settings::new().with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: rim(&b),
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    let done = blend(&b, &[ask], cx).map(|b| b.done.body);
    (b, done)
}

/// Row `PF8635` (t2 1290U): the plate of [`a_ball_pocket_s_chamfer_runs_past_the_plate_s_side`]
/// with the far edge of its top rounded 2, 13 from the pocket. The chamfer runs past the top's
/// near side, a crease; the top's smooth end at the round is out of its reach and changes nothing.
#[test]
fn a_ball_pocket_s_chamfer_runs_past_a_side_of_a_top_rounded_far_off() {
    let plate = block([-20.0, -24.0, -10.0], [40.0, 30.0, 10.0]);
    let plate = round(&plate, &[edge_at(&plate, [-20.0, 0.0, 0.0])], 2.0).unwrap();
    let plain = cut(&plate, &ball([0.0; 3], 5.0));
    let (b, done) = on_the_net(&plain, [0.0; 3], (5.0, 2.0), false);
    let after = done.unwrap();
    sound("rounded far off", &after);
    let taken = vol(&b) - vol(&after);
    let want = 62.128_810_801_355;
    assert!((taken - want).abs() < 1e-6 * want, "{taken}, not {want}");
}

/// Row `PF8635` (t2 1290U), the case lab's `hole_rim_over_round` at `hx` 20, chamfer 12: a hole in
/// the flat of a plate whose edge is rounded 10, chamfered so far that its foot on the top rolls
/// on down the round, a face the rim does not run along. The body is 19071.615069 (an integral
/// apart from the kernel); the sheet of the flat run on past it gave 19197.036. Refused, whether
/// the rim is one edge or two.
#[test]
fn a_hole_s_chamfer_that_rolls_on_onto_a_round_beside_its_top_is_refused() {
    let plate = block([0.0; 3], [50.0, 50.0, 10.0]);
    let plate = round(&plate, &[edge_at(&plate, [0.0, 25.0, 10.0])], 10.0).unwrap();
    let hole = cylinder([20.0, 25.0, -1.0], [0.0, 0.0, 1.0], 5.0, 12.0);
    let plain = cut(&plate, &hole);
    for split in [false, true] {
        let e = refused(on_the_net(&plain, [20.0, 25.0, 10.0], (5.0, 12.0), split).1);
        assert_eq!(e.name(), "blend_unrolled", "split {split}: {e:?}");
    }
}

/// Row `PF7505` (t2 1260X): the same pocket with the whole part tilted, the ball's seam toward the plate's
/// open side, so the chamfer runs past the side across the seam. The twin's ball is a net, and it takes
/// off what the analytic pocket does, its repair said once.
///
/// Row `PF10048`: the last four are the same part turned or moved by a little. At a quarter of the rim
/// the Newton of a station beside a line of the ball's net went round its last bits for all its steps,
/// and the station ran out of work: refused as a rail with no box over no length (`trace_rail`).
#[test]
fn a_tilted_ball_pocket_s_chamfer_runs_past_the_side_across_its_seam() {
    let want = 62.128_810_801_355;
    for (o, z, x) in [
        ([0.0; 3], [0.3, -0.4, 0.86], [1.0, 0.2, 0.0]),
        ([2000.0, 0.3, -1.7], [-0.5, 0.2, 0.7], [0.3, 1.0, 0.1]),
        (
            [
                0.000_587_182_407_528_979_5,
                0.000_502_932_113_041_816_3,
                -9.362_168_856_741_083e-5,
            ],
            [0.3, -0.4, 0.86],
            [1.0, 0.2, 0.0],
        ),
        (
            [0.0; 3],
            [0.299_049_915_743_009_43, -0.400_880_618_070_819_54, 0.86],
            [1.0, 0.2, 0.0],
        ),
        (
            [0.0; 3],
            [
                -0.911_407_428_348_197_4,
                -0.699_599_937_187_535_7,
                -0.776_310_416_258_845_9,
            ],
            [
                0.673_394_838_461_549_6,
                -0.825_303_957_494_573_7,
                0.870_790_723_635_065_2,
            ],
        ),
        (
            [0.0; 3],
            [
                0.884_932_320_283_335,
                -0.337_895_454_981_562_9,
                0.368_096_567_195_628_9,
            ],
            [
                0.326_485_543_593_034_06,
                -0.346_166_668_911_577,
                -0.823_960_811_377_500_5,
            ],
        ),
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

/// Row `PF10223`: a ball's pocket in the middle of a turned block, its rim chamfered on the NURBS twin.
/// The ball's seam is cut back at the rail and read again on the net, as its other end, at the pole, may
/// lie a rounding past the net's domain; at these turns both its uses were read at one side of the
/// net's cut, and the face's loop stood open by the whole turn (refused `AtSeam`).
///
/// Row `PF9581`: the last is built whether a section beside a line of the net is followed by its slopes or
/// by its stretches; with the slopes it comes to the net's cut, as the two before it do.
#[test]
fn a_turned_ball_pocket_s_rim_is_chamfered_across_its_seam_on_a_net() {
    for (size, [x, y], z_axis, x_axis, d) in [
        (
            [
                12.978_696_901_708_563,
                14.039_829_257_502_69,
                12.541_120_728_294_76,
            ],
            [6.429_444_939_548_702, 5.699_051_427_216_465],
            [
                0.789_580_394_510_213_3,
                -0.973_777_684_893_741_2,
                0.767_928_684_471_202_3,
            ],
            [
                -0.649_588_017_330_768_2,
                -0.482_131_283_078_154_1,
                0.643_013_655_931_696_3,
            ],
            0.840_341_379_948_051_8,
        ),
        (
            [
                33.345_966_044_471_2,
                22.662_049_244_783_375,
                6.163_609_609_048_37,
            ],
            [14.133_138_471_095_105, 10.146_081_015_796_119],
            [
                -0.290_637_284_984_507_36,
                -0.394_198_169_534_512_03,
                0.653_212_266_119_037_4,
            ],
            [
                -0.754_827_878_680_825_6,
                -0.890_487_563_424_502,
                -0.401_651_490_349_930_2,
            ],
            0.434_425_469_598_404_33,
        ),
        (
            [
                29.097_427_791_976_06,
                28.197_501_325_964_208,
                11.952_144_756_607_238,
            ],
            [12.095_575_674_765_84, 15.911_911_070_880_567],
            [
                -0.934_489_941_235_637_6,
                -0.078_313_763_074_644,
                0.660_205_215_994_703_4,
            ],
            [
                0.736_121_225_502_632_8,
                0.891_964_041_383_272_6,
                0.805_735_199_906_563,
            ],
            1.946_908_970_388_869_8,
        ),
    ] {
        pocket_rim_chamfered([0.0; 3], size, [x, y], [z_axis, x_axis], d);
    }
}

/// Chamfers by `d` the rim of a ball pocket of radius 3 in a block of `size` at `o` on nets, its middle at
/// `at` on the top, and holds the body to the closed form.
fn pocket_rim_chamfered(
    o: [f64; 3],
    size: [f64; 3],
    [x, y]: [f64; 2],
    [z_axis, x_axis]: [[f64; 3]; 2],
    d: f64,
) {
    let r = 3.0;
    let case = format!("chamfer {d} at {o:?}");
    let up = frame(o, z_axis, x_axis);
    let [ax, ay, az] = [up.x(), up.y(), up.z()].map(Vec3::from);
    let middle = up.origin() + ax * x + ay * y + az * size[2];
    let (plate, ball) = with_cx(|cx| {
        let plate = scx_make::block(&up, size.map(mm), cx).unwrap();
        let f = Frame::new(middle, az, ax).unwrap();
        (plate.body, scx_make::sphere(&f, mm(r), cx).unwrap().body)
    });
    let b = scx_bodyq::nurbs_twin(&cut(&plate, &ball), &[])
        .unwrap()
        .body;
    let edges: Vec<EdgeId> = (b.edges())
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.0, 0.37, 1.0].iter().all(|k| {
                let q = curve.point(interval.min() + k * interval.length()) - middle;
                q.dot(az).abs() < 1e-6 && (q.length() - r).abs() < 1e-6
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!edges.is_empty(), "{case}: no rim");
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    let done = with_cx(|cx| blend(&b, &[ask], cx).map(|b| b.done.body));
    let done = done.unwrap_or_else(|e| panic!("{case}: {e:?}"));
    sound(&case, &done);
    // the chamfer is traced on the nets, some 6e-7 mm off its cone over tens of mm2
    let off = vol(&b) - vol(&done) - sphere_on_plane_chamfer(r, d);
    assert!(off.abs() < 5e-5, "{case}: {off:e}");
}

/// Row `PF9581`: a rim 1.4e4 mm out. Its section there ends on a line of the ball's net, and the crossing
/// with that line was not placed: the side of the plane was not sure 2e-10 mm from it, and the next
/// place asked was eight times as far (refused `NoSection`).
#[test]
fn a_ball_pocket_s_rim_is_chamfered_far_out_where_its_section_ends_on_a_line() {
    pocket_rim_chamfered(
        [
            8_872.690_234_267_973,
            -7_368.988_902_630_717,
            -8_218.598_192_581_077,
        ],
        [
            37.643_181_054_523_92,
            24.900_904_659_709_397,
            10.159_425_768_231_847,
        ],
        [16.264_886_444_143_553, 12.924_430_658_085_692],
        [
            [
                -0.934_968_106_765_166_5,
                0.250_352_630_621_145_9,
                0.935_958_667_245_141_7,
            ],
            [
                0.939_565_683_522_840_5,
                0.239_631_183_195_831_54,
                -0.906_400_816_479_268_5,
            ],
        ],
        1.717_776_065_375_994_6,
    );
}

/// Row `PF10223`: a ball bored along its axis, on nets: each rim of the bore runs once round a pole of the
/// ball, one with the net's turn and one against it, and the ball's seam closes the turn between them.
/// Both rims chamfered take off what they do on the plain ball. A loop open by the turn stays refused:
/// the seam's use on either side of the net's cut, put on the other's side, ends no body.
#[test]
fn a_loop_open_by_a_turn_round_a_ball_s_pole_stays_refused() {
    let plain = cut(
        &ball([0.0; 3], 3.0),
        &cylinder([0.0, 0.0, -5.0], [0.0, 0.0, 1.0], 1.0, 10.0),
    );
    let twin = scx_bodyq::nurbs_twin(&plain, &[]).unwrap().body;
    let rims = |b: &Brep| -> Vec<EdgeId> {
        (b.edges())
            .filter(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => [0.0, 0.37, 0.8].iter().all(|k| {
                    let q = curve.point(interval.min() + k * interval.length());
                    (fmath::hypot(q.x, q.y) - 1.0).abs() < 1e-7
                        && (q.z.abs() - 8.0_f64.sqrt()).abs() < 1e-7
                }),
                EdgeShape::Collapsed => false,
            })
            .map(scx_brep::Edge::id)
            .collect()
    };
    let takes = |case: &str, b: &Brep| {
        let after = chamfer(b, &rims(b), 0.3).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        sound(case, &after);
        vol(b) - vol(&after)
    };
    let (want, taken) = (takes("plain", &plain), takes("nets", &twin));
    assert!(
        want > 0.1 && (taken - want).abs() < 5e-5,
        "{taken} vs {want}"
    );

    let u = |g: &UseGeom| match g {
        UseGeom::Pcurve { curve, interval } => curve.point(interval.mid()).x,
        UseGeom::Point(at) => at.x,
    };
    let (ball, seam) = (twin.faces())
        .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .find_map(|f| {
            let uses: Vec<_> = f.record().loops.iter().flat_map(|l| &l.uses).collect();
            let twice = |e: EdgeId| uses.iter().filter(|x| x.edge == e).count() == 2;
            let seam = uses.iter().map(|x| x.edge).find(|&e| twice(e))?;
            // the bore's own seam is a line
            let EdgeShape::Curve { curve, interval } = twin.edge(seam)?.shape() else {
                return None;
            };
            let q = curve.point(interval.mid());
            (fmath::hypot(q.x, q.y) > 2.0).then(|| (f.id(), seam))
        })
        .expect("the ball's seam");
    for (from, by) in [(0.0, 1.0), (1.0, -1.0)] {
        let mut draft = twin.edit();
        let moved = draft.edit_face(ball, |rec| {
            let mut n = 0;
            for x in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
                if x.edge == seam
                    && (u(&x.geom) - from).abs() < 1e-9
                    && let UseGeom::Pcurve { curve, .. } = &mut x.geom
                {
                    *curve =
                        scx_brep::pcurve::shifted(curve, [by, 0.0], [Some(1.0), None]).unwrap();
                    n += 1;
                }
            }
            n
        });
        assert_eq!(moved, Some(1), "the seam's use at {from}");
        let open = draft.finish(&scx_brep::Document::default());
        let cause = open.map(|_| ()).unwrap_err().cause;
        assert!(
            matches!(
                cause,
                FinishCause::Geometry(GeometryCause::LoopOpenInUv { face, gap, .. })
                    if face == ball && (gap - 1.0).abs() < 1e-9
            ),
            "from {from}: {cause:?}"
        );
    }
}

/// What a blend takes off the plate about a hole whose wall is `hole(h)` from its axis at the
/// depth `h`, and `made(h)` once blended, down to `depth`, both cut off at the side `gap` away: the
/// discs summed by Simpson's rule over `s`, `h = depth s^2` (a round leaves the top along it).
fn taken_past_a_side(
    gap: f64,
    depth: f64,
    hole: impl Fn(f64) -> f64,
    made: impl Fn(f64) -> f64,
) -> f64 {
    let disc = |rho: f64| {
        let past = if rho > gap {
            rho * rho * fmath::acos(gap / rho) - gap * (rho * rho - gap * gap).sqrt()
        } else {
            0.0
        };
        PI * rho * rho - past
    };
    let n = 200_000_u32;
    (0..=n)
        .map(|i| {
            let weight = match i {
                _ if i == 0 || i == n => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            let s = f64::from(i) / f64::from(n);
            let h = depth * s * s;
            weight * 2.0 * depth * s / (3.0 * f64::from(n)) * (disc(made(h)) - disc(hole(h)))
        })
        .sum()
}

/// The holes of radius 5 at the top of a plate of [`a_rim_s_blend_past_the_side_is_the_analytic_one_on_nets`].
#[derive(Debug, Clone, Copy, PartialEq)]
enum Hole {
    /// A ball about a point of the top, its axis along this.
    Ball([f64; 3]),
    /// A bore square to the top.
    Bore,
    /// A cone's pocket narrowing 3 across for 4 down.
    Cone,
}

impl Hole {
    fn tool(self) -> Brep {
        let (z, x) = ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        with_cx(|cx| match self {
            Self::Ball(axis) => {
                scx_make::sphere(&frame([0.0; 3], axis, [1.0, 0.2, 0.0]), mm(5.0), cx)
                    .unwrap()
                    .body
            }
            Self::Bore => {
                scx_make::cylinder(&frame([0.0, 0.0, -20.0], z, x), mm(5.0), mm(40.0), cx)
                    .unwrap()
                    .body
            }
            Self::Cone => {
                scx_make::cone(
                    &frame([0.0, 0.0, -4.0], z, x),
                    [mm(2.0), mm(8.0)],
                    mm(8.0),
                    cx,
                )
                .unwrap()
                .body
            }
        })
    }

    /// What a chamfer or a round `d` of the rim takes off, the side `gap` from the axis: in the
    /// section through the axis, a chamfer's line from `d` along the top to `d` along the wall
    /// (ruling D59), a round's circle about the point `d` off both.
    fn taken(self, gap: f64, round: bool, d: f64) -> f64 {
        let r = 5.0;
        let ball = |h: f64| (r * r - h * h).sqrt();
        let arc = |a: f64, h: f64| a - (d * d - (d - h) * (d - h)).max(0.0).sqrt();
        match (self, round) {
            (Self::Ball(_), false) => {
                let (s, c) = (fmath::sin(d / r), fmath::cos(d / r));
                taken_past_a_side(gap, r * s, ball, |h| r + d + (r * c - r - d) * h / (r * s))
            }
            (Self::Ball(_), true) => {
                let a = (r * r + 2.0 * r * d).sqrt();
                taken_past_a_side(gap, d * r / (r + d), ball, |h| arc(a, h))
            }
            (Self::Bore, false) => taken_past_a_side(gap, d, |_| r, |h| r + d - h),
            (Self::Bore, true) => taken_past_a_side(gap, d, |_| r, |h| arc(r + d, h)),
            (Self::Cone, false) => {
                taken_past_a_side(gap, 0.8 * d, |h| r - 0.75 * h, |h| r + d - 2.0 * h)
            }
            (Self::Cone, true) => {
                taken_past_a_side(gap, 0.4 * d, |h| r - 0.75 * h, |h| arc(r + 0.5 * d, h))
            }
        }
    }
}

/// A ball lying on its side, its poles in the plate's top.
const FLAT: [f64; 3] = [1.0, 0.0, 0.0];

/// Rows `PF8422`, `PF8469` and `PF8857`: a 40 x 30 x 10 plate with a hole of radius 5 in its top, 5.5 or 6 from
/// its side, the whole rim chamfered or rounded 2, so past the side. It takes off the closed form
/// whatever is a net: the plate's planes with the wall kept, the wall alone, or both. A ball leaning in
/// an upright plate stays a sphere in the twin of the whole part. The
/// wall left as it is stays what it was. With geometry promotion disabled no net is read as a
/// plane: the chamfers roll on the nets, their sheets trimmed at the side, within 1e-6 of the
/// volume they take off, and so do eleven of the eighteen rounds (rows `PF8635` and `PF8857`). Six more
/// cross the seam of a wall that is a net in a plate of nets (row `PF8923`): the sheet is the sampled
/// fit there, and they are 1.6e-6 to 3.4e-6 of the volume short. The last, the ball lying on its side that is a net with
/// the plate, is refused by name.
#[test]
fn a_rim_s_blend_past_the_side_is_the_analytic_one_on_nets() {
    let cases = [
        (Hole::Ball([0.3, -0.4, 0.86]), 6.0),
        (Hole::Ball([-0.5, 0.2, 0.7]), 5.5),
        (Hole::Ball([0.0, 0.0, 1.0]), 6.0),
        (Hole::Ball(FLAT), 5.5),
        (Hole::Bore, 6.0),
        (Hole::Bore, 5.5),
        (Hole::Cone, 5.5),
    ];
    // row PF8469: solidcore builds the bore so too, chamfered 2 at 6 from the side
    assert!((Hole::Bore.taken(6.0, false, 2.0) - 69.286_654).abs() < 1e-6);
    let ball = Hole::Ball([0.0, 0.0, 1.0]).taken(6.0, false, 2.0);
    assert!((ball - 62.128_810_801).abs() < 1e-7, "{ball}");
    let mut rounds = Vec::new();
    for (hole, gap) in cases {
        let plate = block([-20.0, gap - 30.0, -10.0], [40.0, 30.0, 10.0]);
        let plain = cut(&plate, &hole.tool());
        let wall: Vec<_> = (plain.faces())
            .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
            .map(scx_brep::Face::id)
            .collect();
        let kept = scx_bodyq::nurbs_twin(&plain, &wall).unwrap().body;
        let mut forms = vec![("planes", kept)];
        let all = scx_bodyq::nurbs_twin(&plain, &[]).unwrap();
        assert!(all.kept.is_empty(), "{hole:?}: {:?}", all.kept);
        forms.push(("all", all.body));
        // rows PF8469 and PF8857: the bore's wall, the cone's, and a ball's net with its poles on
        // the rim, whose rounded pole was read as bending by a radius of nothing
        // (`trace_offset_collapses`)
        if matches!(hole, Hole::Bore | Hole::Cone) || hole == Hole::Ball(FLAT) {
            let one = scx_bodyq::nurbs_twin_of(&plain, &wall).unwrap();
            forms.push(("wall", one.body));
        }
        for (nets, b) in &forms {
            let edges = rim(b, 5.0);
            for round in [false, true] {
                let want = hole.taken(gap, round, 2.0);
                for (proofs, promoted) in [
                    (Proofs::Sample, true),
                    (Proofs::Prove, true),
                    (Proofs::Sample, false),
                ] {
                    let case = format!(
                        "{hole:?} {gap} from the side, nets {nets}, round {round}, {proofs:?}, promotion {promoted}"
                    );
                    let doc = scx_brep::Document::default();
                    let settings = Settings::new()
                        .with_proofs(proofs)
                        .with_geometry_promotion_disabled(!promoted);
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let (size, section) = if round {
                        (Size::Radius(mm(2.0)), Section::Circle)
                    } else {
                        (Size::Chamfer(Chamfer::Equal(mm(2.0))), Section::Chord)
                    };
                    let edges = edges.clone();
                    let done = blend(
                        b,
                        &[BlendAsk {
                            edges,
                            size,
                            section,
                        }],
                        cx,
                    );
                    let done = done.map(|b| b.done.body);
                    if !promoted && round {
                        match &done {
                            Err(e) => {
                                assert_eq!(e.name(), "blend_unrolled", "{case}: {e:?}");
                                continue;
                            }
                            Ok(_) => rounds.push((hole, gap, *nets)),
                        }
                    }
                    let after = done.unwrap_or_else(|e| panic!("{case}: {e:?}"));
                    sound(&case, &after);
                    let taken = vol(b) - vol(&after);
                    // a chamfer or a round on a net is a sampled ring (row PF8635)
                    // over a net wall's seam beside a net the round's sheet is sampled too (row
                    // PF8923)
                    let over_seam = round && *nets == "all";
                    let within = match (promoted, over_seam) {
                        (true, _) => 1e-7,
                        (false, true) => 4e-6 * want,
                        (false, false) => 1e-6 * want,
                    };
                    assert!((taken - want).abs() < within, "{case}: {taken} for {want}");
                }
            }
        }
    }
    let [leans, over] = [[0.3, -0.4, 0.86], [-0.5, 0.2, 0.7]].map(Hole::Ball);
    let built = [
        (leans, 6.0, "planes"),
        (leans, 6.0, "all"),
        (over, 5.5, "planes"),
        (over, 5.5, "all"),
        (Hole::Ball([0.0, 0.0, 1.0]), 6.0, "planes"),
        (Hole::Ball([0.0, 0.0, 1.0]), 6.0, "all"),
        (Hole::Ball(FLAT), 5.5, "planes"),
        (Hole::Ball(FLAT), 5.5, "wall"),
        (Hole::Bore, 6.0, "planes"),
        (Hole::Bore, 6.0, "all"),
        (Hole::Bore, 6.0, "wall"),
        (Hole::Bore, 5.5, "planes"),
        (Hole::Bore, 5.5, "all"),
        (Hole::Bore, 5.5, "wall"),
        (Hole::Cone, 5.5, "planes"),
        (Hole::Cone, 5.5, "all"),
        (Hole::Cone, 5.5, "wall"),
    ];
    assert_eq!(rounds, built);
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
/// the four sides at every size of the report there: the face between them closes to a point. The
/// pin names the touch as where (`FaceClosesToPoint`). Here the pockets with a ball's or a cone's
/// wall and the dome are refused, by any refusal, as the pin's own +x case (the rim's seam at the
/// touch) takes any.
///
/// The hole is built (`past_opening::rim_past_edge`): the round of its whole rim, cut off by the
/// plate's side. The part has no wall left along the line of the touch before the round either. It leaves `32000 - 200 pi - ∫ (1 - sqrt(1 - (6 - r)^2)) r (2 pi - 2 acos(5 / r)) dr`
/// over `5..6`, 31365.2376, worked outside the kernel.
#[test]
fn a_round_of_a_rim_touching_another_edge_is_refused_and_a_holes_is_built_on_every_side() {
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
                let after = round(&body, &edges, size);
                if name == "hole" {
                    let after = after.unwrap_or_else(|e| panic!("{name} at ({dx}, {dy}): {e:?}"));
                    let report = with_cx(|cx| scx_check::check(&after, cx, Scope::Full)).unwrap();
                    assert!(
                        report.class == Class::Solid
                            && report.list.is_empty()
                            && report.undecided.is_empty(),
                        "({dx}, {dy}): {report:?}"
                    );
                    let v = vol(&after);
                    assert!((v - 31_365.237_6).abs() < 1e-5, "({dx}, {dy}): {v}");
                } else if let Ok(after) = after {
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

/// Row PF9141: the rim of a ball pocket kept a sphere in a plate of nets, its axis leaning so that
/// the rim goes round it from the sphere's seam. The loop a sampled march finds there was closed by
/// a span run back round the ball and split to the resolution, 192 s for a chamfer of 0.15 s, with
/// the right body at the end. Held by the work the operation counts, not by a time.
///
/// The volumes are the ring between the ball and the chord from `5 + d` on the top to the foot `d`
/// of arc round the ball: discs summed over the depth, apart from any kernel (row PF8447).
#[test]
fn a_leaning_ball_pocket_s_rim_in_nets_is_chamfered_in_little_work() {
    let plate = block([-20.0, -21.0, -10.0], [40.0, 30.0, 10.0]);
    let turned = frame([0.0; 3], [0.3, -0.4, 0.86], [1.0, 0.2, 0.0]);
    let whole = with_cx(|cx| scx_make::sphere(&turned, mm(5.0), cx).unwrap().body);
    let plain = cut(&plate, &whole);
    let sphere: Vec<_> = (plain.faces())
        .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
        .map(scx_brep::Face::id)
        .collect();
    let nets = scx_bodyq::nurbs_twin(&plain, &sphere).unwrap().body;
    for (d, truth) in [(0.5, 3.979_316), (2.0, 63.692_195)] {
        // 7,179 and 51,254 as counted for the narrower; the span run back took 3,344,573 under Sample.
        // 50,000 under Prove before the work inside a blend was told (row PF13345), the same work.
        for (proofs, most) in [(Proofs::Sample, 10_000), (Proofs::Prove, 60_000)] {
            let name = format!("{d} {proofs:?}");
            let settings = Settings::new().with_proofs(proofs);
            let doc = scx_brep::Document::default();
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let ask = BlendAsk {
                edges: rim(&nets, 5.0),
                size: Size::Chamfer(Chamfer::Equal(mm(d))),
                section: Section::Chord,
            };
            let done = blend(&nets, &[ask], &mut cx)
                .unwrap_or_else(|e| panic!("{name}: {e:?}"))
                .done;
            assert!(done.report.work <= most, "{name}: {}", done.report.work);
            sound(&name, &done.body);
            let taken = vol(&nets) - vol(&done.body);
            assert!((taken - truth).abs() < 2e-4, "{name}: {taken}, not {truth}");
        }
    }
}

/// A ball of radius 5 cut out of a plate's top, `gap` from its side, the rim chamfered where the
/// plate's planes are NURBS faces and the ball a sphere still (row `PF8447`): what the chamfer takes
/// is what it takes off the plate of planes. Read as offsets from the faces it took the volume of
/// feet 1.708 along the top and 1.450 round the ball for the 2 asked, 40.605619, with no word.
///
/// The volumes are the ring between the ball and the chord from `5 + d` on the top to the foot `d` of
/// arc round the ball, cut off at the side: discs summed over the depth, apart from any kernel.
#[test]
fn a_ball_pocket_kept_a_sphere_in_a_plate_of_nets_is_chamfered_as_in_planes() {
    let axes = [[0.0, 0.0, 1.0], [0.3, -0.4, 0.86], [-0.5, 0.2, 0.7]];
    for (gap, d, truth) in [
        (9.0, 0.5, 3.979_316),
        (9.0, 2.0, 63.692_195),
        (9.0, 3.5, 184.697_637),
        (4.0, 0.5, 3.113_462),
        (4.0, 2.0, 48.119_018),
    ] {
        for axis in axes {
            let plate = block([-20.0, gap - 30.0, -10.0], [40.0, 30.0, 10.0]);
            let turned = frame([0.0; 3], axis, [1.0, 0.2, 0.0]);
            let whole = with_cx(|cx| scx_make::sphere(&turned, mm(5.0), cx).unwrap().body);
            let plain = cut(&plate, &whole);
            let sphere: Vec<_> = (plain.faces())
                .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
                .map(scx_brep::Face::id)
                .collect();
            let nets = scx_bodyq::nurbs_twin(&plain, &sphere).unwrap().body;
            // the plate's faces are the nets, the ball's is not
            for f in nets.faces() {
                match f.surface() {
                    Surface::Sphere(_) => assert!(sphere.contains(&f.id())),
                    Surface::Nurbs(_) => assert!(!sphere.contains(&f.id())),
                    s => panic!("{s:?}"),
                }
            }
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let name = format!("gap {gap} d {d} axis {axis:?} {proofs:?}");
                let settings = Settings::new().with_proofs(proofs);
                let doc = scx_brep::Document::default();
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let ask = BlendAsk {
                    edges: rim(&nets, 5.0),
                    size: Size::Chamfer(Chamfer::Equal(mm(d))),
                    section: Section::Chord,
                };
                let out = blend(&nets, &[ask], &mut cx)
                    .unwrap_or_else(|e| panic!("{name}: {e:?}"))
                    .done
                    .body;
                sound(&name, &out);
                let taken = vol(&nets) - vol(&out);
                assert!((taken - truth).abs() < 2e-4, "{name}: {taken}, not {truth}");
            }
        }
    }
}
