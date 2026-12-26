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

use scx_brep::{Brep, FaceId};
use scx_check::{Class, Scope};
use scx_num::math::{Affine, Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetFacesError, offset_faces, shell};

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
