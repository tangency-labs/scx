// Written for solidcorex. Apache-2.0.
//! A chamfer that runs on from a straight edge round the rounded end of a leaning wall, and a small
//! round along its upper edge (pin #36947, row `PF7802`).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, InsertError, Size};
use scx_bodyq::{ChainAngles, tangent_edge_chain};
use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_check::{Scope, Undecided};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::Segment;
use scx_surface::blend::Section;

use crate::sc::{
    blended, block, chamfer, common, cut, edge_at, extrude_in, extrude_xy, frame, line, mm, p2,
    polygon, round, sound, vol, with_cx,
};

/// The `(y, z)` profile along x from `x0` to `x1`.
fn laid_along_x(profile: Vec<Segment>, x0: f64, x1: f64) -> Brep {
    let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    extrude_in(&f, profile, vec![], x0, x1)
}

/// The tangent chain of `picks` at one `angle` (radians).
fn chain_at(b: &Brep, picks: &[EdgeId], angle: f64) -> Vec<EdgeId> {
    tangent_edge_chain(
        b,
        picks,
        &[],
        ChainAngles::one(angle),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .edges
}

/// `edges` chamfered `d1` along the face of each that faces up more and `d2` along the other
/// (the pin's `chamfer_sides_facing(.., [0, 0, 1])`).
fn chamfer_facing_up(b: &Brep, edges: &[EdgeId], d1: f64, d2: f64) -> Result<Brep, InsertError> {
    let up = Vec3::new(0.0, 0.0, 1.0);
    let leans: Vec<_> = edges
        .iter()
        .map(|&e| {
            let pair =
                scx_blend::edge_faces_along(b, e, up, &mut Budget::unlimited(), &Stop::new());
            (e, pair.unwrap())
        })
        .collect();
    let sides = scx_blend::sides_kept_along_chains(b, &leans).unwrap();
    let asks: Vec<BlendAsk> = edges
        .iter()
        .zip(sides)
        .map(|(&e, along)| BlendAsk {
            edges: vec![e],
            size: Size::Chamfer(scx_blend::Chamfer::Distances {
                first: mm(d1),
                second: mm(d2),
                along,
            }),
            section: Section::Chord,
        })
        .collect();
    with_cx(|cx| scx_blend::blend(b, &asks, cx).map(|d| d.done.body))
}

/// How the bar's top is drawn: flat, then a parabola; or one curve, flat to `t^4` at its start.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Top {
    TwoCurves,
    OneCurve,
}

/// A bar along x, 16 wide, its top flat at `y = -8` and bent up, its end leaning `lean` off
/// square and rounded 2 along the top.
fn slanted_bar(lean: f64, top: Top) -> Brep {
    let mut profile = vec![
        line([-8.0, 8.0], [-8.0, 0.0]),
        line([-8.0, 0.0], [8.0, 0.0]),
        line([8.0, 0.0], [8.0, 11.0]),
    ];
    let pick_y = match top {
        Top::TwoCurves => {
            let (a, b, c) = ([0.7925, 8.0], [5.271, 8.0], [8.0, 11.0]);
            let third =
                |p: [f64; 2], q: [f64; 2]| p2((p[0] + 2.0 * q[0]) / 3.0, (p[1] + 2.0 * q[1]) / 3.0);
            profile.push(Segment::cubic(
                p2(8.0, 11.0),
                third(c, b),
                third(a, b),
                p2(a[0], a[1]),
            ));
            profile.push(line(a, [-8.0, 8.0]));
            -3.644_875
        }
        Top::OneCurve => {
            let q = [8.0, 6.0, 3.0, 0.0, -4.0, -8.0];
            let z = [11.0, 9.0, 8.0, 8.0, 8.0, 8.0];
            let controls: Vec<_> = (0..6).map(|i| p2(q[i], z[i])).collect();
            let top = Segment::bezier(&controls).unwrap();
            profile.push(top);
            top.point_at(0.8).x
        }
    };
    let bar = laid_along_x(profile, -20.0, 20.0);
    let t = fmath::tan(lean);
    let past = extrude_xy(
        polygon(&[
            [-30.0 * t, -30.0],
            [60.0, -30.0],
            [60.0, 30.0],
            [30.0 * t, 30.0],
        ]),
        vec![],
        -5.0,
        35.0,
    );
    let b = cut(&bar, &past);
    let z = 8.0
        + match top {
            Top::TwoCurves => 0.0,
            // Bernstein at 0.2 from the flat end
            Top::OneCurve => 5.0 * fmath::powi(0.2, 4) * 0.8 + 3.0 * fmath::powi(0.2, 5),
        };
    let e = edge_at(&b, [pick_y * t, pick_y, z]);
    // the top is two faces where it is two curves: the end's top edge is their tangent chain
    round(&b, &chain_at(&b, &[e], 0.17), 2.0).unwrap()
}

/// The chamfer `d` of the top's straight edge, which runs on round the end's round and down its
/// upright edge.
fn chamfered_bar(b: &Brep, d: f64, by_sides: bool) -> Brep {
    let chain = chain_at(b, &[edge_at(b, [-10.0, -8.0, 8.0])], 0.17);
    assert_eq!(chain.len(), 3, "the chain");
    let got = if by_sides {
        chamfer_facing_up(b, &chain, d, d)
    } else {
        chamfer(b, &chain, d)
    }
    .unwrap();
    sound("chamfer", &got);
    got
}

/// The straight edge's faces meet square and the upright's at 90 degrees less the lean, so a
/// chamfer held at one offset is right on one of them only: 0.888 mm3 along the top for 0.8 at 3
/// degrees. It takes `d^2 / 2` by the mm along the top and `d^2 / 2 cos(lean)` up the end, for every
/// lean, for both ways to draw the same kind of top. Drawn as one curve, a lean past square was then
/// refused (`CornerSolve`): the seam it rolls over stands 1e-8 off the spline.
#[test]
fn a_chamfer_running_on_into_a_leaning_end_keeps_its_size() {
    let d = 0.4;
    for top in [Top::TwoCurves, Top::OneCurve] {
        for lean in [-3.0_f64, -0.5, 0.0, 0.5, 1.0, 3.0].map(f64::to_radians) {
            let b = slanted_bar(lean, top);
            for by_sides in [true, false] {
                let got = chamfered_bar(&b, d, by_sides);
                let taken = |lo: [f64; 3], size: [f64; 3]| {
                    let slab = block(lo, size);
                    vol(&common(&b, &slab)) - vol(&common(&got, &slab))
                };
                let along = taken([-15.0, -9.0, 6.0], [10.0, 3.0, 3.0]);
                let upright = taken([-6.0, -9.0, 1.0], [12.0, 3.0, 4.0]);
                let want = [d * d / 2.0 * 10.0, d * d / 2.0 * fmath::cos(lean) * 4.0];
                assert!(
                    (along - want[0]).abs() < 1e-5 && (upright - want[1]).abs() < 1e-5,
                    "{top:?} lean {lean} by sides {by_sides}: {along}, {upright} for {want:?}"
                );
            }
        }
    }
}

/// Then a small round along the chamfer's upper edge, on round the end's round and down its
/// upright edge. The seams of the top and of the chamfer cross that edge at a slant there, one rail
/// of the round meeting its seam before the joint of the two links and the other past it (lean past
/// square), or the round's rail meeting the slight crease between the chamfer's two faces past the
/// joint (lean back: the ball of 0.05 rolls over the crease, the larger ones swing over it by more
/// than the zone and their rounds meet on a rib, row `PF12088`). Every such cell was refused
/// (`RollOn`, `Rib`).
/// The round is tangent to faces that meet at 135 degrees: it takes `r^2 (tan(pi / 8) - pi / 8)` by
/// the mm along the top, and about that by the mm round the end, whose upright's wedge is up to 1.5
/// degrees off.
#[test]
fn a_small_round_along_that_chamfer_runs_on_round_the_end() {
    let d = 0.4;
    for top in [Top::TwoCurves, Top::OneCurve] {
        for degrees in [-3.0_f64, 0.5, 3.0] {
            let lean = degrees.to_radians();
            let bar = slanted_bar(lean, top);
            let b = chamfered_bar(&bar, d, true);
            for r in [0.05, 0.1, 0.2] {
                let what = format!("{top:?} lean {degrees} r {r}");
                let chain = chain_at(&b, &[edge_at(&b, [-10.0, d - 8.0, 8.0])], 0.17);
                let got = round(&b, &chain, r);
                let got = got.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                if degrees < 0.0 && (r == 0.1 || (r == 0.2 && matches!(top, Top::TwoCurves))) {
                    // the chamfer and the round may be left undecided beside the crease, no finding
                    // (at 0.2 since a cylinder's normal in a round comes from its angle, scx#575)
                    let report = with_cx(|cx| scx_check::check(&got, cx, Scope::Full)).unwrap();
                    assert_eq!(report.class, scx_check::Class::Solid, "{what}");
                    assert!(
                        report.list.is_empty()
                            && report.unchecked.is_empty()
                            && !report.ran_short(),
                        "{what}: {report:?}"
                    );
                    let chamfer = |f| b.face(f).is_some() && bar.face(f).is_none();
                    let made = |f| b.face(f).is_none();
                    let beside = |u: &Undecided| {
                        matches!(u, Undecided::SsiRefused {
                            a, b, cause: scx_ssi::SsiError::Unresolved { .. },
                        } if (chamfer(*a) && made(*b)) || (chamfer(*b) && made(*a)))
                    };
                    assert!(
                        report.undecided.len() <= 1 && report.undecided.iter().all(beside),
                        "{what}: {:?}",
                        report.undecided
                    );
                } else {
                    sound(&what, &got);
                }
                let taken = |lo: [f64; 3], size: [f64; 3]| {
                    let slab = block(lo, size);
                    vol(&common(&b, &slab)) - vol(&common(&got, &slab))
                };
                let by_mm = r * r * (fmath::tan(PI / 8.0) - PI / 8.0);
                let along = taken([-15.0, -9.0, 7.0], [10.0, 3.0, 2.0]);
                // from x = -4: the rest of the top, a quarter turn of 2 and 1 of the upright
                let end = taken([-4.0, -9.0, 5.0], [5.0, 3.0, 4.0]);
                let round_end = by_mm * (2.0 - (8.0 - d) * fmath::tan(lean) + PI + 1.0);
                assert!(
                    (along - 10.0 * by_mm).abs() < 1e-6
                        && (end - round_end).abs() < 0.08 * round_end,
                    "{what}: {along} for {}, {end} for about {round_end}",
                    10.0 * by_mm
                );
            }
        }
    }
}

/// The largest angle between the normals of two faces of the chamfer on their common edge, `off` from
/// the joint of `chain` it starts at. The chain has two joints 0.02 apart at the top of the end's
/// round, about a short link; the faces turn against each other at one of them.
fn crease_at(b: &Brep, chain: &[EdgeId], off: f64) -> f64 {
    let linked = |v: scx_brep::VertexId| {
        let on = |e: &&EdgeId| b.edge(**e).unwrap().ends().contains(&v);
        chain.iter().filter(on).count()
    };
    let mut most = 0.0_f64;
    for joint in b
        .vertices()
        .filter(|v| linked(v.id()) == 2 && v.point().z > 7.9)
    {
        for crease in joint.edges().filter(|e| !chain.contains(&e.id())) {
            // the top's seam runs up or level from the joint
            let far = [crease.start(), crease.end()].map(scx_brep::Vertex::point);
            if far[0].z.min(far[1].z) > joint.point().z - 0.3 {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = crease.shape() else {
                continue;
            };
            let [lo, hi] = [interval.min(), interval.max()];
            let apart = |p: &Point3| ((*p - joint.point()).length() - off).abs();
            let at = (0..=4000)
                .map(|k| curve.point(lo + (hi - lo) * f64::from(k) / 4000.0))
                .min_by(|p, q| apart(p).total_cmp(&apart(q)))
                .unwrap();
            let normals: Vec<_> = crease
                .fins()
                .map(|f| {
                    let s = b.face(f.face).unwrap().surface();
                    let foot = s.invert(at, None, None, &mut Budget::unlimited(), &Stop::new());
                    let n = s.normal(foot.unwrap().foot().at, [Approach::Above; 2]);
                    n.unwrap().as_vec()
                })
                .collect();
            let (m, n) = (normals[0], normals[1]);
            most = most.max(fmath::atan2(m.cross(n).length(), m.dot(n).abs()));
        }
    }
    most
}

/// Leaning back, a round asked by its chord's width, that of the ball of 0.1 between faces at 135
/// degrees: the ball swings over the crease by more than the zone, the width by less, so the width
/// must not be read as the ball's radius. Refused, where the round of 0.1 turns at the crease and
/// builds (row `PF12088`).
#[test]
fn a_chord_s_width_is_not_the_ball_that_swings_over_the_crease() {
    let r = 0.1;
    let width = 2.0 * r * fmath::sin(PI / 8.0);
    for top in [Top::TwoCurves, Top::OneCurve] {
        let b = chamfered_bar(&slanted_bar((-3.0_f64).to_radians(), top), 0.4, true);
        let chain = chain_at(&b, &[edge_at(&b, [-10.0, -7.6, 8.0])], 0.17);
        let angle = crease_at(&b, &chain, r * fmath::tan(PI / 8.0));
        let zone = b.resolution().zone().mm();
        assert!(
            r * angle > zone && width * angle < zone,
            "{top:?}: {angle} radians at the crossing"
        );
        let got = blended(&b, &chain, Size::ChordWidth(mm(width)), Section::Circle);
        assert!(
            matches!(got, Err(InsertError::Rib { .. })),
            "{top:?} by its width: {:?}",
            got.map(|b| vol(&b))
        );
        let round = blended(&b, &chain, Size::Radius(mm(r)), Section::Circle);
        assert!(round.is_ok(), "{top:?} by its radius: {:?}", round.err());
    }
}
