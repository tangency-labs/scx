// Written for solidcorex. Apache-2.0.
//! Tests of the route of a pair whose shared edge is a smooth joint at its middle and a crease
//! at an end (`shares_unbanded_joint`, row `PF6383`).
//!
//! The wall is `y = 0`, `0 <= x <= 1`, `-1 <= z <= 0`: an extrusion, so a procedural face. The
//! sheet joins it along `z = 0`: at each `x` the cubic from `(y, z) = (0, 0)` with the handles
//! `(h(x), 0.3)`, `(1, 0.3)` and an end `tip`. It leaves the wall at a straight angle where
//! `h = 0` and turns aside by `atan(h / 0.3)` elsewhere. `h` is a quadratic spline, zero but on
//! its first span, `x < 1/4`, where it falls from 0.3 (45 degrees) to nothing.

use std::sync::Arc;

use scx_brep::{
    Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId, ShellRecord,
    UseGeom, VertexRecord,
};
use scx_curve::{Curve2, Line, Line2};
use scx_num::budget::Stop;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::Net;
use scx_surface::{Extrusion, Procedural};

use super::*;
use crate::{Fold, fold};

/// The sheet's far edge clear of the wall, and one past it: the sheet comes back through
/// `y = 0` below `z = 0`.
const CLEAR: [f64; 2] = [1.0, 0.0];
const ACROSS: [f64; 2] = [-1.0, -1.0];

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// How the two faces are drawn.
#[derive(Clone, Copy)]
struct Drawn {
    /// The sheet's far edge, in `(y, z)`.
    tip: [f64; 2],
    /// Where the joint is cut into two edges, if it is.
    cut: Option<f64>,
    /// Whether the crease is at `x = 1`.
    mirrored: bool,
    /// Whether the shared edges run against `x`.
    backward: bool,
    /// The end (`x` = 0 or 1) at which the sheet's first handle has no length, so that it has
    /// no normal at that corner.
    stalled: Option<usize>,
}

const ONE: Drawn = Drawn {
    tip: CLEAR,
    cut: None,
    mirrored: false,
    backward: false,
    stalled: None,
};

/// The two faces, and their shared edges in order along `x`.
fn body(drawn: Drawn) -> (Brep, Vec<EdgeId>) {
    let Drawn {
        tip,
        cut,
        mirrored,
        backward,
        stalled,
    } = drawn;
    let doc = Document::default();
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let mut knots = vec![0.0, 0.0, 0.0, 0.25, 0.5, 1.0, 1.0, 1.0];
    let mut xs = vec![0.0, 0.125, 0.375, 0.75, 1.0];
    let mut h = vec![0.3, 0.0, 0.0, 0.0, 0.0];
    if mirrored {
        knots = knots.iter().rev().map(|k| 1.0 - k).collect();
        xs = xs.iter().rev().map(|x| 1.0 - x).collect();
        h.reverse();
    }
    let section = |x: f64, h: f64| {
        let handle = match stalled {
            Some(end) if x == end as f64 => [0.0, 0.0],
            _ => [h, 0.3],
        };
        [[0.0, 0.0], handle, [1.0, 0.3], tip].map(|[y, z]| [x, y, z])
    };
    let cubic = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let net = xs
        .iter()
        .zip(&h)
        .flat_map(|(&x, &h)| section(x, h))
        .collect();
    let sheet = NurbsSurface::new(
        KnotVector::new(2, knots).unwrap(),
        cubic(),
        Net::new(5, 4, net).unwrap(),
        None,
    );
    let straight = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let foot = NurbsCurve::new(straight, vec![[0.0, 0.0, -1.0], [1.0, 0.0, -1.0]], None);
    let wall = Extrusion::new(
        &Curve::Nurbs(Arc::new(foot.unwrap())),
        ext(0.0, 1.0),
        Vec3::new(0.0, 0.0, 1.0),
        ext(0.0, 1.0),
    );
    let wall = Procedural::new(wall.unwrap()).unwrap();

    let line = |o: [f64; 3], v: [f64; 3]| {
        let (o, v) = (Point3::new(o[0], o[1], o[2]), Vec3::new(v[0], v[1], v[2]));
        Curve::Line(Line::new(o, v).unwrap())
    };
    let run = |o: [f64; 2], v: [f64; 2]| {
        Curve2::Line(Line2::new(Point2::new(o[0], o[1]), Vec2::new(v[0], v[1])).unwrap())
    };
    let mut at = |x: f64, y: f64, z: f64| {
        d.add_vertex(VertexRecord::new(Point3::new(x, y, z)))
            .unwrap()
    };
    let stops: Vec<f64> = [Some(0.0), cut, Some(1.0)].into_iter().flatten().collect();
    let joint: Vec<_> = stops.iter().map(|&x| at(x, 0.0, 0.0)).collect();
    let low = [0.0, 1.0].map(|x| at(x, 0.0, -1.0));
    let far = [0.0, 1.0].map(|x| at(x, tip[0], tip[1]));
    let (first, last) = (joint[0], joint[joint.len() - 1]);
    let mut edge = |curve: Curve, interval: Extent1d, ends| {
        d.add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
            .unwrap()
    };
    let unit = ext(0.0, 1.0);

    // the shared edges run on `x`, or on `-x` from `-1` to `0`
    let way = if backward { -1.0 } else { 1.0 };
    let shared: Vec<(EdgeId, Extent1d)> = stops
        .windows(2)
        .zip(joint.windows(2))
        .map(|(x, v)| {
            let (on, ends) = if backward {
                (ext(-x[1], -x[0]), [v[1], v[0]])
            } else {
                (ext(x[0], x[1]), [v[0], v[1]])
            };
            (edge(line([0.0; 3], [way, 0.0, 0.0]), on, ends), on)
        })
        .collect();
    let rise = |x: f64| line([x, 0.0, -1.0], [0.0, 0.0, 1.0]);
    let up = [
        edge(rise(0.0), unit, [low[0], first]),
        edge(rise(1.0), unit, [low[1], last]),
    ];
    let bottom = edge(line([0.0, 0.0, -1.0], [1.0, 0.0, 0.0]), unit, low);
    let ends = [(0.0, h[0]), (1.0, h[4])].map(|(x, h)| {
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(cubic(), section(x, h).to_vec(), None).unwrap(),
        ))
    });
    let [e0, e1] = ends;
    let out = [
        edge(e0, unit, [first, far[0]]),
        edge(e1, unit, [last, far[1]]),
    ];
    let top = edge(line([0.0, tip[0], tip[1]], [1.0, 0.0, 0.0]), unit, far);

    // each face's loop counter-clockwise in its own `(x, height)`
    let used = |e: EdgeId, sense: Sense, curve: Curve2, interval: Extent1d| {
        EdgeUse::new(e, sense, UseGeom::Pcurve { curve, interval })
    };
    let (fwd, rev) = (Sense::Forward, Sense::Reversed);
    let along = |v: f64, sense: Sense| -> Vec<EdgeUse> {
        let mut uses: Vec<EdgeUse> = shared
            .iter()
            .map(|&(e, on)| {
                let sense = if backward { sense.reversed() } else { sense };
                used(e, sense, run([0.0, v], [way, 0.0]), on)
            })
            .collect();
        if sense == rev {
            uses.reverse();
        }
        uses
    };
    let side = |e: EdgeId, x: f64, sense: Sense| used(e, sense, run([x, 0.0], [0.0, 1.0]), unit);
    let mut of_sheet = along(0.0, fwd);
    of_sheet.extend([
        side(out[1], 1.0, fwd),
        used(top, rev, run([0.0, 1.0], [1.0, 0.0]), unit),
        side(out[0], 0.0, rev),
    ]);
    let mut of_wall = vec![
        used(bottom, fwd, run([0.0, 0.0], [1.0, 0.0]), unit),
        side(up[1], 1.0, fwd),
    ];
    of_wall.extend(along(1.0, rev));
    of_wall.push(side(up[0], 0.0, rev));
    for (surface, uses) in [
        (Surface::Procedural(Arc::new(wall)), of_wall),
        (Surface::Nurbs(Arc::new(sheet.unwrap())), of_sheet),
    ] {
        let loops = vec![LoopRecord::new(uses)];
        d.add_face(FaceRecord::new(surface, [shell, shell], loops))
            .unwrap();
    }
    let done = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    (done, shared.into_iter().map(|s| s.0).collect())
}

fn faces(b: &Brep) -> [FaceId; 2] {
    let ids: Vec<FaceId> = b.faces().map(Face::id).collect();
    [ids[0], ids[1]]
}

/// The pair's answer and the work it took.
fn ask(b: &Brep, limit: u64, stop: &Stop) -> (Result<Said, CheckError>, u64) {
    let [x, y] = faces(b);
    let mut budget = Budget::new(limit);
    let said = crate::faces_cross_pairs(b, &[(x, y)], &mut budget, stop);
    (said, budget.used())
}

type Said = (Vec<Finding>, Vec<Undecided>);

#[test]
fn a_crease_at_either_end_either_way_round_is_read() {
    for mirrored in [false, true] {
        for backward in [false, true] {
            let (b, e) = body(Drawn {
                mirrored,
                backward,
                ..ONE
            });
            let zone = b.resolution().zone().mm();
            let edge = b.edge(e[0]).unwrap();
            let [x, y] = faces(&b);
            for pair in [[x, y], [y, x]] {
                let said = format!("mirrored {mirrored} backward {backward}");
                let smooth = Some(Fold::Apart { smooth: true });
                assert_eq!(fold(edge, pair, zone), smooth, "{said}");
                assert!(crate::creased_at_an_end(edge, pair, zone), "{said}");
                assert!(!shares_unbanded_joint(&b, &e, |_| false, pair, zone));
            }
        }
    }
}

/// The edge cut at `x = 1/2`: the first half is creased at `x = 0`, the second is tangent all
/// along. The first does not excuse the second, in either order; its band does.
#[test]
fn a_second_unbanded_joint_still_refuses_the_pair() {
    let (b, e) = body(Drawn {
        cut: Some(0.5),
        ..ONE
    });
    let zone = b.resolution().zone().mm();
    let pair = faces(&b);
    let creased = |i: usize| crate::creased_at_an_end(b.edge(e[i]).unwrap(), pair, zone);
    assert!(creased(0) && !creased(1));
    let refused = |slow: &[EdgeId], band: &[EdgeId]| {
        shares_unbanded_joint(&b, slow, |x| band.contains(&x), pair, zone)
    };
    assert!(!refused(&[e[0]], &[]));
    assert!(refused(&[e[1]], &[]));
    assert!(refused(&[e[0], e[1]], &[]) && refused(&[e[1], e[0]], &[]));
    assert!(refused(&[e[0], e[1]], &[e[0]]));
    assert!(!refused(&[e[0], e[1]], &[e[1]]));
}

/// An end with no normal shows nothing: the crease at the other end is still read, and with the
/// crease's own end unread the edge stays an unbanded joint.
#[test]
fn an_unreadable_end_shows_no_crease() {
    for (stalled, creased) in [(1, true), (0, false)] {
        let (b, e) = body(Drawn {
            stalled: Some(stalled),
            ..ONE
        });
        let zone = b.resolution().zone().mm();
        let edge = b.edge(e[0]).unwrap();
        let pair = faces(&b);
        assert!(crate::leavings_of(edge, pair, zone, stalled as f64).is_none());
        assert_eq!(crate::creased_at_an_end(edge, pair, zone), creased);
        assert_eq!(
            shares_unbanded_joint(&b, &e, |_| false, pair, zone),
            !creased
        );
    }
}

/// Tangent along three quarters of its length and creased at one end, the pair is still read
/// whole: a sheet clear of the wall is clean, one that comes back through it is found. On any
/// budget short of that the pair is undecided, never clean.
#[test]
fn a_long_tangent_run_hides_no_crossing_and_no_spent_budget() {
    for (tip, crosses) in [(CLEAR, false), (ACROSS, true)] {
        for cut in [None, Some(0.5)] {
            for stalled in [None, Some(0), Some(1)] {
                let (b, _) = body(Drawn {
                    tip,
                    cut,
                    stalled,
                    ..ONE
                });
                let said = format!("tip {tip:?} cut {cut:?} stalled {stalled:?}");
                let (got, used) = ask(&b, u64::MAX, &Stop::new());
                let (list, undecided) = got.unwrap();
                assert!(undecided.is_empty(), "{said}: {undecided:?}");
                let found = matches!(list.as_slice(), [Finding::FacesCross { .. }]);
                assert!(
                    if crosses { found } else { list.is_empty() },
                    "{said}: {list:?}"
                );
                for k in 0..16 {
                    let limit = used * k / 16;
                    let (got, spent) = ask(&b, limit, &Stop::new());
                    let (list, undecided) = got.unwrap();
                    assert!(spent <= limit, "{said}: {spent} of {limit}");
                    assert!(
                        !undecided.is_empty() || crosses && !list.is_empty(),
                        "{said}: clean on {limit} of {used}"
                    );
                }
            }
        }
    }
}

/// On a budget its band cannot be proved in, the edge is unbanded: whether its crease can be read
/// (the nets are asked) or not (the pair is refused), what is said is that the budget ran out,
/// as more of it proves the band (row `PF6377`).
#[test]
fn a_band_lost_to_the_budget_is_the_budget_s_on_either_route() {
    for stalled in [None, Some(1), Some(0)] {
        let (b, _) = body(Drawn { stalled, ..ONE });
        let limit = if stalled.is_some() { 100 } else { 30 };
        let (list, undecided) = ask(&b, limit, &Stop::new()).0.unwrap();
        assert!(list.is_empty(), "{stalled:?}: {list:?}");
        assert!(
            matches!(
                undecided.as_slice(),
                [Undecided::FacesCross {
                    why: Why::Exhausted,
                    ..
                }]
            ),
            "{stalled:?}: {undecided:?}"
        );
    }
}

#[test]
fn a_stop_is_a_stop() {
    let (b, _) = body(ONE);
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        ask(&b, u64::MAX, &stop).0,
        Err(CheckError::Cancelled)
    ));
}
