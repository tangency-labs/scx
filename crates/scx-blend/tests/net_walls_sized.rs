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

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, NotHonoured, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::cert::{Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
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
fn bowed(body: Brep, q: [f64; 3], out: [f64; 3]) -> Brep {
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
    r * xc - 0.5 * (xc * (r * r - xc * xc).sqrt() + r * r * scx_num::fmath::asin(xc / r))
}

fn kept_section(r: f64) -> f64 {
    kept_over(T, r)
}

/// The section taken where the round rolls past, on the narrow face continued: the ball tangent
/// to both faces, `∫_0^T (r - sqrt(r^2 - (r - x)^2)) dx`.
fn past_section(r: f64) -> f64 {
    let under = |w: f64| 0.5 * (w * (r * r - w * w).sqrt() + r * r * scx_num::fmath::asin(w / r));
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
/// round rolls past and names the edge, or is refused by name.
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
                        let (v, want) = (vol(&b.done.body), volume_less(past_section(5.0)));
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
