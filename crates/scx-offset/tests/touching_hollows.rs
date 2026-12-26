// Written for solidcorex. Apache-2.0.
//! Shells and moved faces of a block whose closed hollow touches a pocket, or another hollow, at a
//! corner or along an edge (the pin's #38821 and #39167, row `PF8954`). Every body is a box less
//! boxes, so what is left is added up cell by cell between the planes of all of them.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanError, BooleanUnsupported};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_num::math::{Affine, Point3, Vec3};
use scx_offset::{
    Join, OffsetError, OffsetFacesError, OffsetUnsupported, TopologyCause, offset_faces, shell,
};

use scx_brep::Document;
use scx_curve::Curve;
use scx_num::extent2d::Extent2d;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use crate::sc_b11::{block, cut, cylinder, face_at, mm, union, vol, with_cx};

/// A box by its lowest and its highest corner.
type Block = ([f64; 3], [f64; 3]);

/// A hollow whose corner (6, 5, 4) is a corner of a pocket from the top and the front.
const CORNER: (Block, &[Block]) = (
    ([0.0; 3], [28.0, 24.0, 8.0]),
    &[
        ([3.5, 5.0, 3.0], [6.0, 8.5, 4.0]),
        ([6.0, -9.0, 4.0], [10.0, 5.0, 99.0]),
    ],
);
/// The same hollow, the pocket 1.5 longer: they touch along an edge.
const EDGE: (Block, &[Block]) = (
    CORNER.0,
    &[CORNER.1[0], ([6.0, -9.0, 4.0], [10.0, 6.5, 99.0])],
);
/// A hollow with an edge on a through pocket's and a corner on a second hollow's.
const CHAIN: (Block, &[Block]) = (
    ([0.0; 3], [24.0, 21.0, 18.0]),
    &[
        ([14.0, 11.0, 8.0], [16.0, 13.5, 9.5]),
        ([10.0, 4.0, -9.0], [12.0, 8.0, 99.0]),
        ([12.0, 8.0, 7.2], [14.0, 11.0, 8.0]),
    ],
);

fn made((lo, hi): Block) -> Brep {
    block(lo, [0, 1, 2].map(|i| hi[i] - lo[i]))
}

fn body((b, cuts): (Block, &[Block])) -> Brep {
    cuts.iter().fold(made(b), |b, &c| cut(&b, &made(c)))
}

/// Volume of the points of `b` out of every one of `cuts`, and, where `hollow` is given, in none of
/// its first box that is out of all its others.
fn left(b: Block, cuts: &[Block], hollow: Option<(Block, &[Block])>) -> f64 {
    let inner = hollow.iter().flat_map(|(h, g)| g.iter().chain([h]));
    let all: Vec<Block> = cuts.iter().chain(inner).copied().collect();
    let planes = [0, 1, 2].map(|i| {
        let mut on: Vec<f64> = all.iter().flat_map(|c| [c.0[i], c.1[i]]).collect();
        on.extend([b.0[i], b.1[i]]);
        on.retain(|x| *x >= b.0[i] && *x <= b.1[i]);
        on.sort_by(f64::total_cmp);
        on
    });
    let within = |p: [f64; 3], c: &Block| (0..3).all(|i| p[i] > c.0[i] && p[i] < c.1[i]);
    let mut sum = 0.0;
    for x in planes[0].windows(2) {
        for y in planes[1].windows(2) {
            for z in planes[2].windows(2) {
                let p = [x, y, z].map(|w| 0.5 * (w[0] + w[1]));
                let empty = cuts.iter().any(|c| within(p, c))
                    || hollow
                        .is_some_and(|(h, g)| within(p, &h) && !g.iter().any(|c| within(p, c)));
                if !empty {
                    sum += (x[1] - x[0]) * (y[1] - y[0]) * (z[1] - z[0]);
                }
            }
        }
    }
    sum
}

fn grown((lo, hi): Block, t: f64) -> Block {
    (lo.map(|x| x - t), hi.map(|x| x + t))
}

/// What a wall of `t` leaves, the top open or closed.
fn walls((b, cuts): (Block, &[Block]), t: f64, open: bool) -> f64 {
    let mut inside = grown(b, -t);
    if open {
        inside.1[2] = b.1[2];
    }
    let near: Vec<Block> = cuts.iter().map(|&c| grown(c, t)).collect();
    left(b, cuts, Some((inside, &near)))
}

/// `b` turned about a slanted axis; its ids stay.
pub fn turned(b: &Brep) -> Brep {
    let axis = Vec3::new(1.0, 2.0, 0.5) * (1.0 / 5.25_f64.sqrt());
    let turn = Affine::rotation(Point3::new(1.0, 2.0, 3.0), axis, 0.7).unwrap();
    with_cx(|cx| {
        let mut d = b.edit();
        d.transform(&turn, cx.doc).unwrap();
        d.finish(cx.doc).unwrap().0
    })
}

/// `got` holds `want` and the full check finds in it only what it finds in `before`: the point
/// where the two corners touched, and touch still.
#[track_caller]
fn right(name: &str, got: &Brep, want: f64, before: &Brep) {
    let v = vol(got);
    assert!(
        (v - want).abs() <= 1e-9 * want,
        "{name}: {v} against {want}"
    );
    let check = |b: &Brep| with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    let (now, was) = (check(got), check(before));
    assert_eq!(now.class, Class::Solid, "{name}");
    assert!(now.undecided.is_empty(), "{name}: {:?}", now.undecided);
    let pinched = |r: &scx_check::Findings, b: &Brep| -> Vec<Point3> {
        r.list
            .iter()
            .map(|f| match f {
                scx_check::Finding::VertexNotManifold { vertex, pieces: 2 } => {
                    b.vertex(*vertex).unwrap().point()
                }
                other => panic!("{name}: {other:?}"),
            })
            .collect()
    };
    let (now, was) = (pinched(&now, got), pinched(&was, before));
    assert!(now.len() <= was.len(), "{name}: {now:?} {was:?}");
    for p in now {
        assert!(
            was.iter().any(|q| (p - *q).length() < 1e-9),
            "{name}: {p:?}"
        );
    }
}

fn at(b: &Brep, p: [f64; 3]) -> FaceId {
    face_at(b, p)
}

fn moved(b: &Brep, faces: &[FaceId], d: f64) -> Result<Brep, OffsetError> {
    let asks: Vec<_> = faces.iter().map(|&f| (f, mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx)).map(|d| d.body)
}

/// The walls round the hollow stay, whether it meets the pocket at a corner or along an edge. Where
/// they touched they touch still: an edge of four faces stays one.
#[test]
fn a_hollow_that_touches_a_pocket_keeps_its_walls() {
    for (name, part, sizes) in [
        ("corner", CORNER, &[0.3, 1.2, 1.9, 2.7][..]),
        ("edge", EDGE, &[0.4, 1.2, 1.9]),
        ("chain", CHAIN, &[0.2, 0.9, 1.9]),
    ] {
        let up = body(part);
        let top = at(&up, [22.0, 18.0, part.0.1[2]]);
        for b in [up.clone(), turned(&up)] {
            for &t in sizes {
                for open in [&[top][..], &[]] {
                    let name = format!("{name}, wall {t}, {} open", open.len());
                    let got = with_cx(|cx| shell(&b, open, mm(-t), Join::Extend, cx))
                        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
                    right(&name, &got.body, walls(part, t, !open.is_empty()), &b);
                }
            }
        }
    }
}

/// Every face but the bottom moved, or all: what stays is the block less its cuts, each box moved
/// by itself. The pocket runs out at the front and the top.
#[test]
fn faces_move_apart_where_a_hollow_touches_a_pocket() {
    for (name, part) in [("corner", CORNER), ("edge", EDGE), ("chain", CHAIN)] {
        let up = body(part);
        let floor = at(&up, [22.0, 18.0, 0.0]);
        let all: Vec<FaceId> = up.faces().map(scx_brep::Face::id).collect();
        let upper: Vec<FaceId> = all.iter().copied().filter(|&f| f != floor).collect();
        for b in [up.clone(), turned(&up)] {
            for (which, picked) in [("all", &all), ("all but the bottom", &upper)] {
                for d in [0.2, -0.2, -0.45] {
                    let mut block = grown(part.0, d);
                    if which != "all" {
                        block.0[2] = 0.0;
                    }
                    let cuts: Vec<Block> = part
                        .1
                        .iter()
                        .map(|&c| {
                            let mut m = grown(c, -d);
                            for i in 0..3 {
                                if c.0[i] < 0.0 {
                                    m.0[i] = -9.0;
                                }
                                if c.1[i] > 90.0 {
                                    m.1[i] = 99.0;
                                }
                            }
                            m
                        })
                        .collect();
                    let name = format!("{name}, {which} by {d}");
                    let got = moved(&b, picked, d).unwrap_or_else(|e| panic!("{name}: {e:?}"));
                    right(&name, &got, left(block, &cuts, None), &b);
                }
            }
        }
    }
}

/// A hollow's corner on a round pocket's rim (the pin's part in other sizes): both moved, out
/// and in. In, the pocket's floor and the hollow's top pass each other and the two share a piece
/// `2 d` high over the part of the pocket's circle that the hollow's rectangle holds.
#[test]
fn faces_move_apart_where_a_hollow_touches_a_round_pocket() {
    let (r, z) = (2.5, 8.0);
    // the hollow's corner is the circle's lowest point in x
    let centre = [20.0, 10.0];
    let hollow = ([13.0, 10.0, 5.5], [17.5, 13.5, z]);
    let b = cut(&made(([0.0; 3], [34.0, 28.0, 14.0])), &made(hollow));
    let b = cut(
        &b,
        &cylinder([centre[0], centre[1], z], [0.0, 0.0, 1.0], r, 14.0),
    );
    let floor = at(&b, [32.0, 26.0, 0.0]);
    let picked: Vec<FaceId> = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| f != floor)
        .collect();
    for d in [0.5_f64, -0.5] {
        let (h, q) = (grown(hollow, -d), r - d);
        let block = (34.0 + 2.0 * d) * (28.0 + 2.0 * d) * (14.0 + d);
        let room: f64 = (0..3).map(|i| h.1[i] - h.0[i]).product();
        let pocket = core::f64::consts::PI * q * q * (14.0 - z);
        // in: x from the circle's left end to the hollow's side, y from its side up
        let shared = if d < 0.0 {
            let n = 20_000;
            let (x0, x1) = (centre[0] - q, h.1[0]);
            let step = (x1 - x0) / f64::from(n);
            // y past the circle's middle by the hollow's side, `d` under it
            let area: f64 = (0..n)
                .map(|i| {
                    // squared, so that the circle's end is reached smoothly
                    let s = (f64::from(i) + 0.5) / f64::from(n);
                    let x = x0 + (x1 - x0) * s * s;
                    let half = (q * q - (x - centre[0]) * (x - centre[0])).max(0.0).sqrt();
                    (half + half.min(-d)) * step * 2.0 * s
                })
                .sum();
            area * -2.0 * d
        } else {
            0.0
        };
        let want = block - room - pocket + shared;
        for b in [b.clone(), turned(&b)] {
            let got = moved(&b, &picked, d).unwrap_or_else(|e| panic!("{d}: {e:?}"));
            let v = vol(&got);
            assert!((v - want).abs() < 1e-6, "{d}: {v} against {want}");
            crate::sc_b11::sound("round pocket", &got);
        }
    }
}

/// A side of one hollow moved where the hollow's corner is another's: the two still touch there or
/// part. And a tab too thin for its move goes, beside a hollow that grows.
#[test]
fn one_face_of_a_touching_hollow_moves() {
    let cuts = &[
        ([9.0, 9.0, 9.0], [16.0, 16.0, 99.0]),
        ([16.0, 16.0, 6.5], [18.5, 18.5, 9.0]),
        ([18.5, 18.5, 9.0], [21.0, 21.0, 11.5]),
    ];
    let part: (Block, &[Block]) = (([0.0; 3], [28.0, 28.0, 18.0]), cuts);
    let up = body(part);
    let picked = at(&up, [18.5, 19.75, 10.25]);
    for b in [up.clone(), turned(&up)] {
        let got = moved(&b, &[picked], 0.3).unwrap();
        let mut now = cuts.to_vec();
        now[2].0[0] += 0.3;
        right("one side", &got, left(part.0, &now, None), &b);
    }
    let base = body((part.0, &cuts[..2]));
    let b = union(&base, &block([28.0, 9.0, 11.0], [9.0, 9.0, 1.0]));
    let picked = [
        [32.0, 13.0, 11.0],
        [32.0, 13.0, 12.0],
        [16.0, 17.0, 7.7],
        [17.0, 16.0, 7.7],
        [17.5, 17.5, 9.0],
    ]
    .map(|p| at(&b, p));
    let got = moved(&b, &picked, -0.6).unwrap();
    let grown = ([15.4, 15.4, 6.5], [18.5, 18.5, 9.6]);
    let want = left(part.0, &[cuts[0], grown], None);
    right("a thin tab", &got, want, &b);
}

/// A pick that is no face of the body, or one given twice, is refused beside a good one as it is
/// alone, in any order.
#[test]
fn a_bad_pick_beside_a_good_one_is_refused() {
    let b = body(CORNER);
    let (good, bad) = (at(&b, [6.0, 6.0, 3.5]), FaceId::from_raw(998_887));
    let far = at(&b, [22.0, 18.0, 8.0]);
    assert!(moved(&b, &[good], 0.3).is_ok());
    for picks in [&[bad][..], &[good, bad], &[bad, good]] {
        let e = moved(&b, picks, 0.3).unwrap_err();
        assert!(
            matches!(e, OffsetError::Faces(OffsetFacesError::NoFace { face }) if face == bad),
            "{picks:?}: {e:?}"
        );
    }
    for picks in [&[good, good][..], &[good, far, good], &[far, good, good]] {
        let e = moved(&b, picks, 0.3).unwrap_err();
        assert!(
            matches!(e, OffsetError::Faces(OffsetFacesError::Repeated { face }) if face == good),
            "{picks:?}: {e:?}"
        );
    }
}

/// The pocket beside whose corner edge, x = 7 and y = 4 from its floor at z = 5 up, a hollow comes to
/// run (the pin's part, #39167), and a hollow that has a corner on that edge's lower end.
const POCKET: Block = ([7.0, -5.0, 5.0], [11.0, 4.0, 20.0]);
const HOLLOW: Block = ([4.0; 3], [7.0, 8.0, 5.0]);

fn beside_pocket(hollow: Block) -> (Block, [Block; 2]) {
    (([0.0; 3], [33.0, 27.0, 9.0]), [hollow, POCKET])
}

/// `b` with each face the spline image of its plane, one degree up; its ids stay.
fn splined(b: &Brep) -> Brep {
    let mut d = b.clone().into_draft();
    for f in b.faces() {
        let on = f.uv_box().unwrap();
        let (u, v) = (on.x_interval(), on.y_interval());
        let over = Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max()).unwrap();
        let image = f.surface().to_nurbs(&over).unwrap();
        let image = image
            .elevate(ParamAxis::U, 1)
            .and_then(|s| s.elevate(ParamAxis::V, 1))
            .unwrap();
        d.face_mut(f.id()).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(image));
    }
    let made = d.finish_unoriented(&Document::default());
    made.map_err(|u| u.cause).unwrap().0
}

/// `r` is the refusal that names the two edges of `b`, each by its middle.
#[track_caller]
fn meets(name: &str, r: Result<Brep, OffsetError>, b: &Brep, on: [[f64; 3]; 2]) {
    let e = r.expect_err(name);
    let OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
        cause: Some(TopologyCause::EdgesMeet { edges }),
        ..
    }) = &e
    else {
        panic!("{name}: {e:?}");
    };
    let mut want = on.map(|p| Some(edge_at(b, p)));
    let mut got = *edges;
    want.sort_unstable();
    got.sort_unstable();
    assert_eq!(got, want, "{name}");
}

/// The straight edge of `b` whose middle is at `p`.
#[track_caller]
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let off = |e: &scx_brep::Edge<'_>| {
        let [u, v] = [e.start().point(), e.end().point()];
        (u + (v - u) * 0.5).distance(p)
    };
    let near = b.edges().find(|e| off(e) < 1e-3).map(scx_brep::Edge::id);
    near.unwrap_or_else(|| panic!("no edge at {p:?}"))
}

/// A hollow whose side is moved so that it runs along the pocket's corner edge: the two empty spaces
/// touch along a line that ends inside a wall, and the material beside it is joined elsewhere (`PF9302`).
/// Refused by both edges, whichever side moved. The pin builds it with the right volume, 7934.6
/// for the top moved by 0.7, as two shells that lie on one another along the line, which the full
/// check refuses.
#[test]
fn a_hollow_moved_along_the_pocket_s_corner_edge_is_refused_by_both_edges() {
    let (block, cuts) = beside_pocket(HOLLOW);
    let up = body((block, &cuts));
    // each side, and the pocket's and the hollow's edge by their middles
    let sides = [
        ([5.5, 6.0, 5.0], [7.0, 4.0, 7.0], [7.0, 4.0, 4.5]),
        ([7.0, 6.0, 4.5], [9.0, 4.0, 5.0], [5.5, 4.0, 5.0]),
        ([5.5, 4.0, 4.5], [7.0, 2.0, 5.0], [7.0, 6.0, 5.0]),
    ];
    for (side, pocket, hollow) in sides {
        let f = at(&up, side);
        for b in [up.clone(), turned(&up), splined(&up)] {
            for d in [0.7, 2.0] {
                let name = format!("side at {side:?} by {d}");
                meets(&name, moved(&b, &[f], -d), &up, [pocket, hollow]);
            }
            // the other way the two come apart
            let got = moved(&b, &[f], 0.3).unwrap();
            crate::sc_b11::sound("moved away", &got);
        }
    }
}

/// The same line reached by a hollow that stood clear: refused alike within the resolution of the
/// line, and built two zones and more short of it and, between planes, past it. Without the refusal
/// the body has the right volume and two shells that touch, and nothing says so.
#[test]
fn a_clear_hollow_moved_onto_the_pocket_s_corner_edge_is_refused_alike() {
    const Z: f64 = 1e-5;
    // the hollow's top is already past the pocket's floor: its side in x, then the one in y
    for (axis, hollow, side, edge) in [
        (
            0,
            ([4.0; 3], [6.0, 8.0, 5.7]),
            [6.0, 6.0, 4.8],
            [6.0, 4.0, 4.85],
        ),
        (
            1,
            ([4.0, 5.0, 4.0], [7.0, 8.0, 5.7]),
            [5.5, 5.0, 4.8],
            [7.0, 5.0, 4.85],
        ),
    ] {
        let (block, cuts) = beside_pocket(hollow);
        let up = body((block, &cuts));
        let f = at(&up, side);
        for (which, b) in [
            ("up", up.clone()),
            ("turned", turned(&up)),
            ("splined", splined(&up)),
        ] {
            for past in [-Z, -0.5 * Z, 0.0, 0.5 * Z, Z] {
                let name = format!("{which} {axis}, {past:e} past");
                meets(
                    &name,
                    moved(&b, &[f], -1.0 - past),
                    &up,
                    [[7.0, 4.0, 7.0], edge],
                );
            }
            for past in [-0.5, -5.0 * Z, -2.0 * Z, 2.0 * Z, 5.0 * Z, 0.5] {
                // between splines the wall opened there is refused, as before
                if which == "splined" && past > 0.0 {
                    continue;
                }
                let name = format!("{which} {axis}, {past:e} past");
                let got = moved(&b, &[f], -1.0 - past).unwrap_or_else(|e| panic!("{name}: {e:?}"));
                crate::sc_b11::sound(&name, &got);
                let mut now = cuts;
                if axis == 0 {
                    now[0].1[0] = 7.0 + past;
                } else {
                    now[0].0[1] = 4.0 - past;
                }
                let (v, want) = (vol(&got), left(block, &now, None));
                assert!((v - want).abs() < 1e-9 * want, "{name}: {v} against {want}");
            }
        }
    }
}

/// Every face moved, so that a post in a ring pocket stands on the four lines round a hollow's top
/// alone: no line opens there without the post coming off, and the refusal stays the Boolean's.
#[test]
fn a_part_held_by_its_lines_alone_keeps_the_refusal() {
    let post = ([11.5, 11.5, 5.0], [16.5, 16.5, 21.0]);
    let ring = cut(&made(([8.0, 8.0, 5.5], [22.0, 22.0, 20.0])), &made(post));
    let b = cut(&made(([0.0; 3], [33.0, 27.0, 9.0])), &ring);
    let b = cut(&b, &made(([12.5, 12.5, 2.5], [15.5, 15.5, 4.5])));
    let all: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    for b in [b.clone(), turned(&b)] {
        let e = moved(&b, &all, -0.5).unwrap_err();
        let kept = matches!(
            e,
            OffsetError::Boolean(BooleanError::Unsupported(
                BooleanUnsupported::NonManifold { .. }
            ))
        );
        assert!(kept, "{e:?}");
        // the block, less the ring 14.8 wide round a post 4.2 wide, and the hollow
        let got = moved(&b, &all, -0.4).unwrap();
        crate::sc_b11::sound("post", &got);
        let want = 32.2 * 26.2 * 8.2 - (14.8 * 14.8 - 4.2 * 4.2) * 3.5 - 3.8 * 3.8 * 2.8;
        assert!((vol(&got) - want).abs() < 1e-9 * want, "{}", vol(&got));
    }
}

/// `b` with its edge `e` a spline of degree two that leaves the line between its ends by `bow` along -x.
fn bowed(b: &Brep, e: EdgeId, bow: f64) -> Brep {
    let mut d = b.clone().into_draft();
    let EdgeShape::Curve { curve, interval } = &mut d.edge_mut(e).unwrap().shape else {
        panic!("an edge without a curve");
    };
    let (a, z) = (interval.min(), interval.max());
    let mut on = [a, 0.5 * (a + z), z].map(|t| curve.point(t));
    // the curve goes half as far as its middle control
    on[1].x -= 2.0 * bow;
    let knots = KnotVector::new(2, vec![a, a, a, z, z, z]).unwrap();
    let new = NurbsCurve::new(knots, on.map(|p| [p.x, p.y, p.z]).to_vec(), None).unwrap();
    *curve = Curve::Nurbs(std::sync::Arc::new(new));
    let made = d.finish_unoriented(&Document::default());
    made.map_err(|u| u.cause).unwrap().0
}

/// What the full check finds in `b`, by name; nothing may be undecided.
fn found(name: &str, b: &Brep) -> Vec<String> {
    let f = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(f.undecided.is_empty(), "{name}: {:?}", f.undecided);
    let kind = |f| {
        format!("{f:?}")
            .split([' ', '{'])
            .next()
            .unwrap()
            .to_owned()
    };
    f.list.iter().map(kind).collect()
}

/// A hollow a zone and a half off the pocket's corner edge is clear of it, also where its own edge there is a
/// spline whose hull leaves that open. Moved onto the line it is refused; other faces still move, also those that make one
/// of the two edges longer or shorter.
#[test]
fn a_gap_that_only_may_have_been_a_touch_excuses_none() {
    for (gap, bow) in [
        (1.5e-5, 0.0),
        (1.5e-5, 4.5e-6),
        (1.8e-5, 4.5e-6),
        (2.1e-5, 4.5e-6),
    ] {
        let name = format!("{gap:e} off, bowed by {bow:e}");
        let x = 7.0 - gap;
        let (block, cuts) = beside_pocket(([4.0; 3], [x, 8.0, 5.7]));
        let up = body((block, &cuts));
        let b = bowed(&up, edge_at(&up, [x, 4.0, 4.85]), bow);
        assert!(found(&name, &b).is_empty(), "{name}");
        meets(
            &name,
            moved(&b, &[at(&b, [x, 6.0, 4.8])], -gap),
            &up,
            [[7.0, 4.0, 7.0], [x, 4.0, 4.85]],
        );
        // moves that leave the gap as it is, though all but the first change one of the two edges
        let pocket = |floor: f64| ([7.0, -5.0, floor], POCKET.1);
        let [wider, higher] = [[34.0, 27.0, 9.0], [33.0, 27.0, 9.5]].map(|hi| ([0.0; 3], hi));
        let lower = ([4.0; 3], [x, 8.0, 5.5]);
        for (what, face, d, block, now) in [
            ("the block wider", [33.0, 20.0, 4.0], 1.0, wider, cuts),
            ("the block higher", [20.0, 20.0, 9.0], 0.5, higher, cuts),
            (
                "the pocket's floor up",
                [8.0, 3.0, 5.0],
                0.2,
                block,
                [cuts[0], pocket(5.2)],
            ),
            (
                "the pocket's floor down",
                [8.0, 3.0, 5.0],
                -0.2,
                block,
                [cuts[0], pocket(4.8)],
            ),
            (
                "the hollow's top down",
                [5.5, 6.0, 5.7],
                0.2,
                block,
                [lower, POCKET],
            ),
        ] {
            let name = format!("{name}, {what}");
            let got = moved(&b, &[at(&b, face)], d).unwrap_or_else(|e| panic!("{name}: {e:?}"));
            assert!(found(&name, &got).is_empty(), "{name}");
            // the bow takes less than 1e-3 mm3 from the walls beside it
            let want = left(block, &now, None);
            assert!((vol(&got) - want).abs() < 1e-3, "{name}: {}", vol(&got));
        }
    }
}

/// A hollow that lies within the zone of the pocket's edge from the start (drawn twice the size and clear, then
/// scaled down) is the input's own touch: other faces move, and its own floor, which leaves the touch where it was.
/// Its top moved on makes the touch longer, and that is refused.
#[test]
fn a_touch_the_part_came_with_is_kept_and_not_made_longer() {
    const GAP: f64 = 6e-6;
    let half = Affine::uniform_scaling(Point3::new(0.0, 0.0, 0.0), 0.5).unwrap();
    let x = 7.0 - GAP;
    let (block, cuts) = beside_pocket(([4.0; 3], [x, 8.0, 5.7]));
    let twice = |(lo, hi): Block| (lo.map(|x| 2.0 * x), hi.map(|x| 2.0 * x));
    let big = body((twice(block), &cuts.map(twice)));
    for bow in [0.0, 1.5e-6] {
        let name = format!("bowed by {bow:e}");
        let b = bowed(&big, edge_at(&big, [2.0 * x, 8.0, 9.7]), 2.0 * bow);
        assert!(found(&name, &b).is_empty(), "{name}");
        let b = with_cx(|cx| {
            let mut d = b.edit();
            d.transform(&half, cx.doc).unwrap();
            d.finish(cx.doc).unwrap().0
        });
        let had = found(&name, &b);
        assert!(had.iter().any(|f| f == "ShellsTouch"), "{name}: {had:?}");
        let floor = ([4.0, 4.0, 4.5], [x, 8.0, 5.7]);
        for (what, face, d, block, hollow) in [
            (
                "wider",
                [33.0, 20.0, 4.0],
                1.0,
                ([0.0; 3], [34.0, 27.0, 9.0]),
                cuts[0],
            ),
            ("floor", [5.5, 6.0, 4.0], 0.5, block, floor),
        ] {
            let name = format!("{name}, {what}");
            let got = moved(&b, &[at(&b, face)], d).unwrap_or_else(|e| panic!("{name}: {e:?}"));
            assert_eq!(found(&name, &got), had, "{name}");
            let want = left(block, &[hollow, POCKET], None);
            assert!((vol(&got) - want).abs() < 1e-3, "{name}: {}", vol(&got));
        }
        meets(
            &format!("{name}, longer"),
            moved(&b, &[at(&b, [5.5, 6.0, 5.7])], -0.7),
            &b,
            [[7.0, 4.0, 7.0], [x, 4.0, 4.85]],
        );
    }
}

/// A pocket's edge and a hollow's bowed towards it, 0.85 of a zone apart at the nearest: moves that leave both curves
/// where they are and the stretch between them no longer still build. The pocket sunk deeper along it is refused.
#[test]
fn a_near_pair_that_stays_is_kept_and_not_made_longer() {
    let x = 7.0 - 1.05e-5;
    let (block, cuts) = beside_pocket(([4.0; 3], [x, 8.0, 5.7]));
    let up = body((block, &cuts));
    let b = bowed(&up, edge_at(&up, [x, 4.0, 4.85]), -2e-6);
    let floor = at(&b, [8.0, 3.0, 5.0]);
    let higher = ([0.0; 3], [33.0, 27.0, 9.5]);
    let shallow = ([7.0, -5.0, 5.2], POCKET.1);
    for (name, face, d, block, pocket) in [
        (
            "the block higher",
            at(&b, [20.0, 20.0, 9.0]),
            0.5,
            higher,
            POCKET,
        ),
        ("the pocket's floor up", floor, 0.2, block, shallow),
    ] {
        let got = moved(&b, &[face], d).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let want = left(block, &[cuts[0], pocket], None);
        assert!((vol(&got) - want).abs() < 1e-3, "{name}: {}", vol(&got));
    }
    let line = [[7.0, 4.0, 7.0], [x, 4.0, 4.85]];
    meets(
        "the pocket's floor down",
        moved(&b, &[floor], -0.2),
        &up,
        line,
    );
}

/// The same moves on the same part turned, 4 and 7 km out, where the allowance for an end found again is held to a
/// thousandth of the zone: what builds at the origin builds there, and what is refused is refused.
#[test]
fn a_near_pair_far_out_answers_as_at_the_origin() {
    let x = 7.0 - 1.05e-5;
    let (block, cuts) = beside_pocket(([4.0; 3], [x, 8.0, 5.7]));
    let up = body((block, &cuts));
    let b = turned(&bowed(&up, edge_at(&up, [x, 4.0, 4.85]), -2e-6));
    let [top, floor] = [[20.0, 20.0, 9.0], [8.0, 3.0, 5.0]].map(|p| at(&up, p));
    let volumes = [
        left(([0.0; 3], [33.0, 27.0, 9.5]), &cuts, None),
        left(block, &[cuts[0], ([7.0, -5.0, 5.2], POCKET.1)], None),
    ];
    for by in [[0.0; 3], [4e6, 0.0, 0.0], [4e6; 3]] {
        let b = with_cx(|cx| {
            let mut d = b.edit();
            let to = Affine::translation(Vec3::new(by[0], by[1], by[2]));
            d.transform(&to, cx.doc).unwrap();
            d.finish(cx.doc).unwrap().0
        });
        for ((face, d), want) in [(top, 0.5), (floor, 0.2)].into_iter().zip(volumes) {
            let got = moved(&b, &[face], d).unwrap_or_else(|e| panic!("{by:?}: {e:?}"));
            assert!((vol(&got) - want).abs() < 1e-2, "{by:?}: {}", vol(&got));
        }
        let line = [[7.0, 4.0, 7.0], [x, 4.0, 4.85]];
        meets(&format!("{by:?}"), moved(&b, &[floor], -0.2), &up, line);
    }
}

/// Between spline walls too, two edges of one shell that share a stretch and no end are two: a pocket's
/// floor level with a tunnel beside it, the pocket's far side moved.
#[test]
fn a_shared_stretch_between_splines_still_builds() {
    let part: (Block, &[Block]) = (
        ([0.0; 3], [60.0, 50.0, 20.0]),
        &[
            ([20.0, 20.0, 3.0], [30.0, 30.0, 99.0]),
            ([30.0, -1.0, 1.0], [40.0, 31.0, 3.0]),
        ],
    );
    let plain = body(part);
    let side = at(&plain, [25.0, 20.0, 10.0]);
    for (which, b) in [("plain", plain.clone()), ("splined", splined(&plain))] {
        let got = moved(&b, &[side], -1.0).unwrap_or_else(|e| panic!("{which}: {e:?}"));
        crate::sc_b11::sound(which, &got);
        // 60 x 50 x 20 less a pocket 10 x 11 x 17 and a tunnel 10 x 31 x 2
        assert!(
            (vol(&got) - 57_510.0).abs() < 1e-6,
            "{which}: {}",
            vol(&got)
        );
        // The direct move keeps the touch too.
        let by = scx_local::Motion::Offset(mm(-1.0));
        let got = with_cx(|cx| scx_offset::direct::move_faces(&b, &[side], by, cx))
            .unwrap_or_else(|e| panic!("direct, {which}: {e:?}"))
            .body;
        crate::sc_b11::sound(which, &got);
        assert!((vol(&got) - 57_510.0).abs() < 1e-6, "direct, {which}");
    }
}

/// Every face in, so that a hollow's corner edge and a pocket's come to one line at 0.5, while a post 0.6 wide on
/// the top is gone at 0.3 (`PF8509`): refused by both edges, and three thousandths of a mm either side right.
#[test]
fn a_hollow_and_a_pocket_that_meet_while_a_post_closes_are_refused_by_both_edges() {
    let cuts = [
        ([20., 10., 10.], [30., 20., 35.]),
        ([9., 21., 5.], [19., 31., 15.]),
    ];
    let stock = body((([0.; 3], [60., 40., 30.]), &cuts));
    let b = union(&stock, &made(([45., 10., 29.], [45.6, 20., 36.])));
    let every: Vec<_> = b.faces().map(scx_brep::Face::id).collect();
    for d in [0.497, 0.503] {
        let w = 10. + 2. * d;
        // past the line the two are one space, and share a corner
        let over = f64::max(2. * d - 1., 0.);
        let shared = over * over * (5. + 2. * d);
        let want = (60. - 2. * d) * (40. - 2. * d) * (30. - 2. * d) - 20. * w * w - w * w * w;
        let got = moved(&b, &every, -d).unwrap();
        right(&format!("{d}"), &got, want + shared, &b);
    }
    let on = [[19., 21., 10.], [20., 20., 20.]];
    meets("the line", moved(&b, &every, -0.5), &b, on);
}
