// Written for solidcorex. Apache-2.0.
//! Row `PF7782`: a round bigger than the wall beside it, on nets (every face its exact NURBS
//! image), with geometry promotion on and off. It keeps the wall's far edge as on stored planes;
//! where a net is not the plane its corners span the round rolls past that edge and says so.
//! Row `PF8174`: the same on walls and sizes whose foot falls between the net's samples.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_blend::{
    BlendAsk, BlendOptions, Blended, Chamfer, EdgeOverflow, InsertError, RollWhy, Size, blend,
    blend_with,
};
use scx_brep::op::{Cx, NoTrace, NotHonoured, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, FaceRecord, UseGeom};
use scx_check::{Class, Scope};
use scx_curve::{Curve2, Line2};
use scx_num::budget::Stop;
use scx_num::cert::{Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{edge_at, extrude_xy, mm, polygon, vol};

/// Prove and Sample, each with geometry promotion on and off.
fn settings() -> Vec<(String, Settings)> {
    [Proofs::Prove, Proofs::Sample]
        .into_iter()
        .flat_map(|p| [false, true].map(|off| (p, off)))
        .map(|(p, off)| {
            let s = Settings::new()
                .with_proofs(p)
                .with_geometry_promotion_disabled(off);
            (format!("{p:?} promotion off {off}"), s)
        })
        .collect()
}

fn with_cx<T>(settings: &Settings, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace))
}

/// The round of `r` on the wall's edge.
fn rounded(body: &Brep, r: f64, settings: &Settings) -> Result<Blended, InsertError> {
    rounded_at(body, EDGE, r, settings)
}

/// The round of `r` on the edge at `at`.
fn rounded_at(
    body: &Brep,
    at: [f64; 3],
    r: f64,
    settings: &Settings,
) -> Result<Blended, InsertError> {
    let asks = [BlendAsk {
        edges: vec![edge_at(body, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    with_cx(settings, |cx| blend(body, &asks, cx))
}

/// `body` with every face its NURBS image.
fn twin(body: &Brep) -> Brep {
    let t = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
    assert!(t.faces().all(|f| matches!(f.surface(), Surface::Nurbs(_))));
    t
}

/// A solid with no finding and nothing undecided under a Full check.
fn sound(what: &str, b: &Brep) {
    let r = with_cx(&Settings::new(), |cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert_eq!(r.class, Class::Solid, "{what}: {r:?}");
    assert!(r.list.is_empty() && r.undecided.is_empty(), "{what}: {r:?}");
}

/// Whether the blend says that it rolled past an edge it was asked to keep.
fn says_past(b: &Blended) -> bool {
    b.done.report.warnings.iter().any(|w| {
        w.kind
            == WarningKind::PickNotHonoured {
                why: NotHonoured::EdgeRolledPast,
            }
    })
}

/// What the blend owes of a net told neither on nor off its own plane: decided by points tried
/// (Sample), or left open (Prove).
fn owes(b: &Blended) -> [bool; 2] {
    let says = |kind| b.done.report.warnings.iter().any(|w| w.kind == kind);
    [
        says(WarningKind::Decided {
            owed: Owed::NetOwnPlane,
        }),
        says(WarningKind::Sampled {
            owed: Owed::NetPlaneUntold,
        }),
    ]
}

/// `body` with the net at the middle `q` of a face bowed by `out` in its middle, its edges where
/// they were.
pub(crate) fn bowed(body: Brep, q: [f64; 3], out: [f64; 3]) -> Brep {
    let q = Point3::new(q[0], q[1], q[2]);
    let mid = |f: &scx_brep::Face<'_>| f.surface().point(f.uv_box().unwrap().mid());
    let face = body
        .faces()
        .min_by(|a, b| (mid(a) - q).length().total_cmp(&(mid(b) - q).length()))
        .unwrap();
    let (id, s, over) = (face.id(), face.surface().clone(), face.uv_box().unwrap());
    let (i, j) = (over.x_interval(), over.y_interval());
    let knots = |e: Extent1d| {
        let (a, b) = (e.min(), e.max());
        KnotVector::new(2, vec![a, a, a, b, b, b]).unwrap()
    };
    let mut points = Vec::new();
    for (a, u) in [0.0, 0.5, 1.0].into_iter().enumerate() {
        for (b, v) in [0.0, 0.5, 1.0].into_iter().enumerate() {
            let mut p = s
                .point(Point2::new(i.evaluate(u), j.evaluate(v)))
                .to_array();
            if (a, b) == (1, 1) {
                // the middle control point's share there is a quarter
                p = [0, 1, 2].map(|k| p[k] + 4.0 * out[k]);
            }
            points.push(p);
        }
    }
    let net = NurbsSurface::new(knots(i), knots(j), Net::new(3, 3, points).unwrap(), None).unwrap();
    let mut d = body.into_draft();
    d.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(net));
    d.finish(&Document::default()).unwrap().0
}

/// The wall's thickness, its depth and its height.
const T: f64 = 4.0;
const DEPTH: f64 = 40.0;
const H: f64 = 42.0;

/// The wall: `T` thick along x, `DEPTH` along y, `H` along z. Its edge at `x = T, y = DEPTH`
/// rounded wider than `T` runs past the far edge of the narrow face `y = DEPTH`, at `x = 0`.
fn wall() -> Brep {
    extrude_xy(
        polygon(&[[0.0, 0.0], [T, 0.0], [T, DEPTH], [0.0, DEPTH]]),
        vec![],
        0.0,
        H,
    )
}

const EDGE: [f64; 3] = [T, DEPTH, 0.5 * H];

/// The section area above the arc of the ball tangent to the wall's side and through the far edge
/// of its narrow face, `t` across: `r xc - ∫_0^xc sqrt(r^2 - s^2) ds`,
/// `xc = sqrt(r^2 - (r - t)^2)`, the ball's foot `xc` down the side.
fn kept_over(t: f64, r: f64) -> f64 {
    let xc = (r * r - (r - t) * (r - t)).sqrt();
    r * xc - 0.5 * (xc * (r * r - xc * xc).sqrt() + r * r * fmath::asin(xc / r))
}

fn kept_section(r: f64) -> f64 {
    kept_over(T, r)
}

/// The section taken where the round rolls past, on the narrow face continued: the ball tangent
/// to both faces, `∫_0^T (r - sqrt(r^2 - (r - x)^2)) dx`.
fn past_section(r: f64) -> f64 {
    let under = |w: f64| 0.5 * (w * (r * r - w * w).sqrt() + r * r * fmath::asin(w / r));
    r * T - under(r) + under(r - T)
}

fn volume_less(section: f64) -> f64 {
    H * (T * DEPTH - section)
}

/// The middle and the outward direction of the faces the decision rests on: the narrow face the
/// round runs past, the one it stays on and one its edge ends on.
const FACES: [(&str, [f64; 3], [f64; 3]); 3] = [
    ("narrow", [0.5 * T, DEPTH, 0.5 * H], [0.0, 1.0, 0.0]),
    ("kept", [T, 0.5 * DEPTH, 0.5 * H], [1.0, 0.0, 0.0]),
    ("end", [0.5 * T, 0.5 * DEPTH, H], [0.0, 0.0, 1.0]),
];

/// On nets the round keeps the far edge, as on planes, in both proof modes, with promotion on or
/// off: nothing is recognized in a net to decide it.
#[test]
fn a_round_past_a_wall_on_nets_keeps_the_far_edge() {
    let (planes, nets) = (wall(), twin(&wall()));
    for r in [4.5, 5.0, 8.0] {
        let want = volume_less(kept_section(r));
        for (name, s) in settings() {
            for (kind, body) in [("planes", &planes), ("nets", &nets)] {
                let what = format!("r {r} {kind} {name}");
                let b = rounded(body, r, &s).unwrap_or_else(|e| panic!("{what}: {e}"));
                sound(&what, &b.done.body);
                let v = vol(&b.done.body);
                assert!((v - want).abs() <= 1e-9 * want, "{what}: {v} != {want}");
                // the round reaches the far edge, so it takes the whole narrow face: 6 - 1 + 1
                assert_eq!(b.done.body.faces().count(), 6, "{what}");
                assert!(
                    !says_past(&b) && owes(&b) == [false; 2],
                    "{what}: {:?}",
                    b.done.report
                );
            }
        }
    }
}

/// Row `PF8174`: the round's foot on a net falls at any height between the net's samples. It was
/// read at the nearest sample, up to 3e-4 beside the foot, where the net and the ball are no
/// further apart than 1.5e-8, and the kept edge's Boolean cut the net's border there and not the
/// ball's.
#[test]
fn a_kept_edge_on_nets_is_built_wherever_the_foot_falls() {
    for ([l, d, h], sizes) in [
        ([8.0, 8.0, 2.0], &[2.5, 3.0][..]),
        ([30.0, 40.0, 3.0], &[5.0]),
        ([30.0, 60.0, 16.0], &[16.5, 17.0, 18.0, 20.0]),
    ] {
        let block = extrude_xy(
            polygon(&[[0.0, 0.0], [l, 0.0], [l, d], [0.0, d]]),
            vec![],
            0.0,
            h,
        );
        let nets = twin(&block);
        for &r in sizes {
            let want = l * (h * d - kept_over(h, r));
            for (name, s) in settings() {
                let what = format!("{l}x{d}x{h} r {r} {name}");
                let b = rounded_at(&nets, [0.5 * l, 0.0, h], r, &s)
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                sound(&what, &b.done.body);
                let v = vol(&b.done.body);
                assert!((v - want).abs() <= 1e-9 * want, "{what}: {v} != {want}");
                assert_eq!(b.done.body.faces().count(), 6, "{what}");
                assert!(
                    !says_past(&b) && owes(&b) == [false; 2],
                    "{what}: {:?}",
                    b.done.report
                );
            }
        }
    }
}

/// A net bowed less than half the zone, its control points too, is on its plane: the far edge is
/// kept, and the body's own records hold the bow (a Full check finds nothing).
#[test]
fn a_net_bowed_within_half_the_zone_keeps_the_far_edge() {
    let want = volume_less(kept_section(5.0));
    for (face, q, out) in FACES {
        for bow in [1e-6, -1e-6] {
            let body = bowed(twin(&wall()), q, out.map(|x| x * bow));
            for (name, s) in settings() {
                let what = format!("{face} {bow} {name}");
                let b = rounded(&body, 5.0, &s).unwrap_or_else(|e| panic!("{what}: {e}"));
                sound(&what, &b.done.body);
                // the bow over the largest of the faces
                let v = vol(&b.done.body);
                assert!(
                    (v - want).abs() <= bow.abs() * DEPTH * H,
                    "{what}: {v} != {want}"
                );
                assert!(
                    !says_past(&b) && owes(&b) == [false; 2],
                    "{what}: {:?}",
                    b.done.report
                );
            }
        }
    }
}

/// A net bowed 3e-6, its middle control point 1.2e-5 off, is neither proved on its plane nor off
/// it. Prove rolls past the far edge, says so and owes the proof; Sample keeps the edge on the
/// points it tried and says that it decided so.
#[test]
fn a_net_not_told_from_its_plane_is_named_and_owed() {
    let (_, q, out) = FACES[2];
    let body = bowed(twin(&wall()), q, out.map(|x| x * 3e-6));
    for (name, s) in settings() {
        let b = rounded(&body, 5.0, &s).unwrap_or_else(|e| panic!("{name}: {e}"));
        let kept = s.proofs == Proofs::Sample;
        let want = volume_less(if kept {
            kept_section(5.0)
        } else {
            past_section(5.0)
        });
        let v = vol(&b.done.body);
        assert!((v - want).abs() <= 1e-3, "{name}: {v} != {want}");
        assert_eq!(says_past(&b), !kept, "{name}: {:?}", b.done.report);
        assert_eq!(owes(&b), [kept, !kept], "{name}: {:?}", b.done.report);
        // the site is asked once a blend, not again where the round is built
        let decided = WarningKind::Decided {
            owed: Owed::NetOwnPlane,
        };
        let warned = &b.done.report.warnings;
        let marks = warned.iter().filter(|w| w.kind == decided).count();
        assert_eq!(marks, usize::from(kept), "{name}: {warned:?}");
    }
}

/// A net proved off its plane, bowed either way, never gives another size with nothing said: the
/// round rolls past and names the edge, or is refused by name. An end face bowed in is a hollow end, as
/// a bite's is, whose normals all still point out along the edge: there the edge is kept (row
/// PF9129).
#[test]
fn a_net_bowed_past_half_the_zone_is_never_silent() {
    let mut built = 0;
    for (face, q, out) in FACES {
        for bow in [1e-4, -1e-4, 1e-2, -1e-2, 0.2, -0.2] {
            let body = bowed(twin(&wall()), q, out.map(|x| x * bow));
            for (name, s) in settings() {
                let what = format!("{face} {bow} {name}");
                match rounded(&body, 5.0, &s) {
                    Ok(b) => {
                        built += 1;
                        let v = vol(&b.done.body);
                        if face == "end" && bow < 0.0 {
                            // the section's prism, its one end short by the bow at most
                            let took = vol(&body) - v;
                            let (area, most) = (kept_section(5.0), kept_section(5.0) * H + 1e-6);
                            assert!(
                                (most - 1e-5 + bow * area..=most).contains(&took),
                                "{what}: {took} != {most}"
                            );
                            sound(&what, &b.done.body);
                            assert!(!says_past(&b), "{what}: {:?}", b.done.report);
                            assert_eq!(owes(&b), [false; 2], "{what}: {:?}", b.done.report);
                            continue;
                        }
                        let want = volume_less(past_section(5.0));
                        // the bow over the end face
                        let room = bow.abs() * T * DEPTH + 1e-6;
                        assert!((v - want).abs() <= room, "{what}: {v} != {want}");
                        assert!(
                            says_past(&b) && owes(&b) == [false; 2],
                            "{what}: {:?}",
                            b.done.report
                        );
                    }
                    // the narrow face kept is not built beside a net (row `PF7881`): refused with
                    // the size that fits, where one was found
                    Err(InsertError::TooLarge { fits, .. }) => {
                        assert_eq!(face, "narrow", "{what}");
                        // the ball that touches the face at its far edge, where a face bowed out
                        // leans by `k`; bowed in, the face's own ends, not bowed, hold it. The
                        // refusal names a hundredth of a millimetre less
                        let k = 4.0 * bow.max(0.0) / T;
                        let most = T / (1.0 + k / (1.0 + k * k).sqrt());
                        assert!((0.0..=0.0101).contains(&(most - fits)), "{what}: {fits}");
                    }
                    Err(e) => assert!(matches!(e, InsertError::Unrolled { .. }), "{what}: {e:?}"),
                }
            }
        }
    }
    assert!(built > 0, "none built: the warning was not tested");
}

/// The block `[0, 10] x [0, 10]`, 20 high, carried on 6 past `(0, 10)` by a flat side that leaves the
/// block's own side outward by `leave` degrees.
fn side_out(leave: f64) -> Brep {
    let a = leave.to_radians();
    let far = [-6.0 * fmath::sin(a), 10.0 + 6.0 * fmath::cos(a)];
    let round = [[0.0, 0.0], [10.0, 0.0], [10.0, far[1]], far, [0.0, 10.0]];
    extrude_xy(polygon(&round), Vec::new(), 0.0, 20.0)
}

/// Row PF9250: a round of 11 on the 10 long edge of a top 10 wide, kept on the top's far edge, where
/// the side past the edge's end turns out by up to 10 degrees. It ends square at that end, on
/// planes and nets alike: cut on the turned side's plane, the nets lost 37.77 at 5 degrees and 67.80
/// at 10. At 60 degrees the side does end the round, on its plane.
#[test]
fn a_kept_round_ends_square_where_the_side_turns_out_a_little() {
    let r = 11.0_f64;
    // the section over the top less its height at the far edge, along y at x
    let far = r - (r * r - 1.0).sqrt();
    let height = |x: f64| r - (r * r - (r - x) * (r - x)).sqrt() - far;
    // in x, by the midpoint rule: over the edge's 10, less what a side `tan` out cuts off
    let taken = |tan: f64| {
        let n = 40_000;
        (0..n)
            .map(|i| (f64::from(i) + 0.5) * 10.0 / f64::from(n))
            .map(|x| height(x) * (10.0 - x * tan) * 10.0 / f64::from(n))
            .sum::<f64>()
    };
    for (leave, want) in [
        (5.0_f64, taken(0.0)),
        (10.0, taken(0.0)),
        (60.0, taken(1.0 / fmath::tan(60.0_f64.to_radians()))),
    ] {
        let planes = side_out(leave);
        let nets = twin(&planes);
        for (on, body) in [("planes", &planes), ("nets", &nets)] {
            for (how, s) in settings() {
                let what = format!("{leave} out, {on}, {how}");
                let done = rounded_at(body, [0.0, 5.0, 20.0], r, &s)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let gone = vol(body) - vol(&done.done.body);
                assert!((gone - want).abs() < 1e-3, "{what}: {gone} for {want}");
                assert!(!says_past(&done), "{what}");
                sound(&what, &done.done.body);
            }
        }
    }
}

/// `body` with every other trim of its net face with a corner at each of `at` moved over by 2e-8 of the
/// face's parameters, 4e-7 mm at most here: no two trims of the face end at one point, so its normal
/// is not read at its corners.
fn corners_unread(body: &Brep, at: [[f64; 3]; 2]) -> Brep {
    let near = |p: Point3, q: [f64; 3]| p.distance(Point3::new(q[0], q[1], q[2])) < 1e-6;
    let face = body
        .faces()
        .find(|f| {
            at.iter()
                .all(|&q| f.uses().any(|u| near(u.start().point(), q)))
        })
        .unwrap();
    let size = face.uv_box().unwrap().size();
    let by = Vec2::new(2e-8 * size.x, 2e-8 * size.y);
    let mut draft = body.edit();
    let moved = |rec: &mut FaceRecord| {
        for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses).step_by(2) {
            let UseGeom::Pcurve { curve, .. } = &mut u.geom else {
                panic!("a trim that is a point");
            };
            *curve = match &*curve {
                Curve2::Line(l) => {
                    Curve2::Line(Line2::new(l.point(0.0) + by, l.direction()).unwrap())
                }
                Curve2::Nurbs(n) => {
                    let points = n.points().iter().map(|[x, y]| [x + by.x, y + by.y]);
                    let weights = n.weights().map(<[f64]>::to_vec);
                    let knots = n.knot_vector().clone();
                    let moved = NurbsCurve::new(knots, points.collect(), weights);
                    Curve2::Nurbs(Arc::new(moved.unwrap()))
                }
                other => panic!("{other:?}"),
            };
        }
    };
    draft.edit_face(face.id(), moved).unwrap();
    draft.finish(&Document::default()).unwrap().0
}

/// Row PF9250, review 1299Z: a round kept on its top's far edge ends square at the end of the edge picked
/// (Brett D166), so it needs no reading of the side there: out or in by 5 degrees, with the side's normal
/// not read, and with the face beside it not read either, it takes the kept section times the edge's 10.
/// (The kept round was refused by name where neither was read, and went on along the side turned in,
/// 393.05.)
#[test]
fn a_side_not_read_at_the_edges_end_is_never_taken_as_turned_out() {
    let r = 11.0_f64;
    let round = |body: &Brep, edge_overflow, s: &Settings| {
        let asks = [BlendAsk {
            edges: vec![edge_at(body, [0.0, 5.0, 20.0])],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }];
        let opts = BlendOptions {
            edge_overflow,
            ..BlendOptions::default()
        };
        with_cx(s, |cx| blend_with(body, &asks, &opts, cx)).map(|m| vol(body) - vol(&m.done.body))
    };
    for leave in [5.0_f64, -5.0] {
        let a = leave.to_radians();
        let far = [-6.0 * fmath::sin(a), 10.0 + 6.0 * fmath::cos(a)];
        let read = twin(&side_out(leave));
        let side = corners_unread(&read, [[0.0, 10.0, 20.0], [far[0], far[1], 0.0]]);
        let both = corners_unread(&side, [[0.0, 0.0, 0.0], [0.0, 10.0, 20.0]]);
        for (how, s) in settings() {
            let what = format!("{leave} out, {how}");
            let want = round(&read, EdgeOverflow::KeepEdges, &s).unwrap();
            // the ball on the wall and on the far edge, its centre 1 past that edge: the section over the
            // top is the centre's height times 10 less the area under the arc
            let level = (r * r - 1.0).sqrt();
            let under =
                0.5 * (r * r * (core::f64::consts::FRAC_PI_2 - fmath::asin(1.0 / r)) - level);
            assert!(
                (want - 10.0 * (10.0 * level - under)).abs() < 1e-5,
                "{what}: {want}"
            );
            for (unread, body) in [("side", &side), ("side and front", &both)] {
                let gone = round(body, EdgeOverflow::KeepEdges, &s).unwrap();
                assert!(
                    (gone - want).abs() < 1e-3,
                    "{what}, {unread}: {gone} for {want}"
                );
            }
            // with promotion off a round rolled past on nets is refused, read or not (`TracedWall`)
            let want = round(&read, EdgeOverflow::RollPast, &s);
            let gone = round(&both, EdgeOverflow::RollPast, &s);
            match (gone, want) {
                (Ok(gone), Ok(want)) => {
                    assert!((gone - want).abs() < 1e-3, "{what}: {gone} for {want}");
                }
                (gone, want) => {
                    let traced = |x: &Result<f64, InsertError>| {
                        matches!(
                            x,
                            Err(InsertError::Unrolled {
                                why: RollWhy::TracedWall { .. },
                                ..
                            })
                        )
                    };
                    assert!(traced(&gone) && traced(&want), "{what}: {gone:?}, {want:?}");
                }
            }
        }
    }
}

/// Row `PF9187`: nets, promotion off, a side turned in by up to 10 degrees past the edge's end. A blend wider than
/// one face beside the edge, or than both, ends square at the edge's end and takes its section times the
/// edge's 10, chamfer and round alike, from a hair past the width on. A chamfer of 10.1 took 752.531667 for
/// 509.95 with a clean check, over the side; rounds did too, or were refused.
#[test]
fn a_blend_on_nets_as_they_are_ends_square_beside_a_side_turned_in() {
    let mut wrong = Vec::new();
    for (w, h) in [(10.0, 10.0), (20.0, 10.0), (10.0, 20.0)] {
        let mut sides: Vec<(String, Vec<scx_planar::Segment>)> = Vec::new();
        for turned in [0.5, 0.8, 5.0 * fmath::tan(9.9_f64.to_radians())] {
            let corners = [[0.0, 0.0], [w, 0.0], [w, 15.0], [turned, 15.0], [0.0, 10.0]];
            sides.push((format!("in {turned}"), polygon(&corners)));
        }
        // a side that turns by so many degrees and goes on in an arc of 30
        for deg in [9.0_f64, -5.0].into_iter().filter(|_| w > h) {
            let turned = deg.to_radians();
            let c = [30.0 * fmath::cos(turned), 10.0 - 30.0 * fmath::sin(turned)];
            let far = [c[0] - (900.0 - (15.0 - c[1]) * (15.0 - c[1])).sqrt(), 15.0];
            let from = fmath::atan2(far[1] - c[1], far[0] - c[0]);
            let run = core::f64::consts::PI - turned - from;
            let outline = vec![
                crate::sc::line([0.0, 0.0], [w, 0.0]),
                crate::sc::line([w, 0.0], [w, 15.0]),
                crate::sc::line([w, 15.0], far),
                crate::sc::arc(c, 30.0, from, run),
                crate::sc::line([0.0, 10.0], [0.0, 0.0]),
            ];
            sides.push((format!("an arc in {deg} degrees"), outline));
        }
        for (side, outer) in sides {
            let body = scx_bodyq::nurbs_twin(&extrude_xy(outer, Vec::new(), 0.0, h), &[])
                .unwrap()
                .body;
            for d in [10.0 + 1e-9, 10.00002, 10.0001, 10.1, 11.0_f64] {
                let past = d - 10.0;
                let both = w == h;
                // under the ball's circle out to `u` from its centre
                let under =
                    |u: f64| 0.5 * (u * (d * d - u * u).sqrt() + d * d * fmath::asin(u / d));
                let level = (d * d - past * past).sqrt();
                let round = if both {
                    let from = d - level;
                    10.0 * from + d * (10.0 - from) - (under(level) - under(past))
                } else {
                    10.0 * d - (0.25 * core::f64::consts::PI * d * d - under(past))
                };
                let chamfer = 0.5 * d * d - past * past * if both { 1.0 } else { 0.5 };
                for (kind, size, section, took) in [
                    (
                        "chamfer",
                        Size::Chamfer(Chamfer::Equal(mm(d))),
                        Section::Chord,
                        chamfer,
                    ),
                    ("round", Size::Radius(mm(d)), Section::Circle, round),
                ] {
                    let asks = [BlendAsk {
                        edges: vec![edge_at(&body, [0.0, 5.0, h])],
                        size,
                        section,
                    }];
                    let options = BlendOptions {
                        edge_overflow: EdgeOverflow::RollPast,
                        ..BlendOptions::default()
                    };
                    let s = Settings::new()
                        .with_proofs(Proofs::Sample)
                        .with_geometry_promotion_disabled(true);
                    let made = with_cx(&s, |cx| {
                        let b = blend_with(&body, &asks, &options, cx)
                            .map_err(|e| format!("{e:.200}"))?;
                        let clean = scx_check::check(&b.done.body, cx, Scope::Full);
                        Ok::<_, String>((vol(&body) - vol(&b.done.body), clean.unwrap().is_clean()))
                    });
                    let want = 10.0 * took;
                    if !matches!(made, Ok((got, true)) if (got - want).abs() < 2e-6) {
                        wrong.push(format!(
                            "{w} by {h}, {side}, {kind} {d}: {made:?}, not {want}"
                        ));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
