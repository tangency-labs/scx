// Written for solidcorex. Apache-2.0.
//! A round that runs into chamfers at a corner, all asked in one blend (row `PF8759`): it ends
//! on the chamfers, as when they are there already. The corner was filled past them, adding 32
//! mm3 to a body the round was to cut.
//!
//! Truth: a convex corner's body is the planes' own (the walls, the wide face, the narrow face
//! and the chamfers) less what lies outside the ball's cylinder on the corner edge, so what the
//! round takes off is the length of each line along the edge from the wide face to the nearest
//! of the others, over the section between the cylinder and the walls ([`off_a_corner`]). No
//! kernel call.
//!
//! Two rounds beside one chamfer (row `PF8825`) end on it the same way: what both take off is
//! each one's, less the piece both would ([`off_both`]).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Blended, Chamfer, InsertError, RollWhy, Size, blend_with};
use scx_bodyq::nurbs_twin_of;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Corner, Region};
use scx_surface::blend::Section;
use scx_taper::Taper;

use crate::sc::{
    block, common, cut, cylinder, edges_at, extrude_in, frame, mm, polygon, sound, vol, with_cx,
};

type V = [f64; 3];

const BOTH: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

/// The box of the report: 50 x 30 where its walls' lines meet the plane z = 18, 14 tall, its
/// walls leaning in by `draft` degrees; or the same as a pocket in a block's top, upside down.
fn leaning_box(draft: f64, pocket: bool) -> Brep {
    let t = fmath::tan(draft.to_radians());
    let (hx, hy) = (25.0 + 18.0 * t, 15.0 + 18.0 * t);
    let up = if pocket { -1.0 } else { 1.0 };
    let f = frame([0.0; 3], [0.0, 0.0, up], [1.0, 0.0, 0.0]);
    let inside = with_cx(|cx| {
        let outline = polygon(&[[-hx, -hy], [hx, -hy], [hx, hy], [-hx, hy]]);
        let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        let span = scx_taper::Span::new(mm(0.0), mm(14.0));
        let lean = Taper::new(draft.to_radians(), Corner::Extend);
        scx_taper::extrude(&region, &f, span, lean, cx)
            .unwrap()
            .body
    });
    if pocket {
        cut(&block([-70.0, -60.0, -20.0], [140.0, 120.0, 20.0]), &inside)
    } else {
        inside
    }
}

/// Points on the four edges of the narrow face, and on the four corner edges: `posts[i]` runs up
/// to where `rim[i]` and `rim[i + 1]` meet.
fn picks(draft: f64, pocket: bool) -> ([V; 4], [V; 4]) {
    let t = fmath::tan(draft.to_radians());
    let up = if pocket { -1.0 } else { 1.0 };
    let (x, y, z) = (25.0 + 4.0 * t, 15.0 + 4.0 * t, 14.0 * up);
    let (cx, cy, cz) = (25.0 + 16.5 * t, 15.0 + 16.5 * t, 1.5 * up);
    (
        [[0.0, -y, z], [x, 0.0, z], [0.0, y, z], [-x, 0.0, z]],
        [[cx, -cy, cz], [cx, cy, cz], [-cx, cy, cz], [-cx, -cy, cz]],
    )
}

/// The 8-point Gauss rule on `n` panels of `[0, 1]`.
fn nodes(n: u32) -> Vec<(f64, f64)> {
    const RULE: [(f64, f64); 4] = [
        (0.183_434_642_495_649_8, 0.362_683_783_378_361_98),
        (0.525_532_409_916_329, 0.313_706_645_877_887_27),
        (0.796_666_477_413_626_7, 0.222_381_034_453_374_48),
        (0.960_289_856_497_536_2, 0.101_228_536_290_376_26),
    ];
    let h = 1.0 / f64::from(n);
    (0..n)
        .flat_map(|k| {
            RULE.iter().flat_map(move |&(x, w)| {
                [-x, x].map(|x| (h * (f64::from(k) + (x + 1.0) / 2.0), w * h / 2.0))
            })
        })
        .collect()
}

/// What a round of `r` takes off the edge through `foot` between two walls (their outward unit
/// normals) of the convex body within the planes `others` (outward normal, offset) besides
/// (module docs): [`nodes`] of `n` each way, the nearest plane changing along a line across the
/// panels.
fn off_convex(walls: [Vec3; 2], foot: Vec3, others: &[(Vec3, f64)], r: f64, n: u32) -> f64 {
    let along = *walls[0].cross(walls[1]).normalized().unwrap();
    let wide = fmath::acos(walls[0].dot(walls[1]));
    let mid = (walls[0] + walls[1]).normalized().unwrap();
    let axis = foot - mid * (r / fmath::cos(wide / 2.0));
    let side = (walls[1] - walls[0] * walls[0].dot(walls[1]))
        .normalized()
        .unwrap();
    let nodes = nodes(n);
    let mut sum = 0.0;
    for half in 0..2 {
        for &(x, w) in &nodes {
            let f = wide / 2.0 * (f64::from(half) + x);
            let from_wall = if half == 0 { f } else { wide - f };
            let out = r / fmath::cos(from_wall);
            for &(y, g) in &nodes {
                let q = r + (out - r) * y;
                let p = axis + (walls[0] * fmath::cos(f) + side * fmath::sin(f)) * q;
                let (mut low, mut high) = (f64::NEG_INFINITY, f64::INFINITY);
                for &(n, d) in others {
                    let slope = n.dot(along);
                    let at = (d - n.dot(p)) / slope;
                    if slope > 0.0 {
                        high = high.min(at);
                    } else {
                        low = low.max(at);
                    }
                }
                sum += w * wide / 2.0 * g * (out - r) * q * (high - low).max(0.0);
            }
        }
    }
    sum
}

/// The plane of a chamfer `size` back along both walls (outward unit normals) from the edge
/// through `on`.
fn chamfer_plane(walls: [Vec3; 2], on: Vec3, size: f64) -> (Vec3, f64) {
    let cos = walls[0].dot(walls[1]);
    let back = (walls[0] * cos - walls[1]).normalized().unwrap();
    let normal = *(walls[0] + walls[1]).normalized().unwrap();
    (normal, normal.dot(on + back * size))
}

/// [`off_convex`] of one corner edge of [`leaning_box`] whose rim edges are chamfered `sizes`
/// back.
fn off_with(draft: f64, sizes: [f64; 2], r: f64, n: u32) -> f64 {
    let a = draft.to_radians();
    let (s, c, t) = (fmath::sin(a), fmath::cos(a), fmath::tan(a));
    let (hx, hy) = (25.0 + 18.0 * t, 15.0 + 18.0 * t);
    // the walls square to x and y, and their edges with the narrow face at z = 14
    let walls = [Vec3::new(c, 0.0, s), Vec3::new(0.0, c, s)];
    let tops = [
        Vec3::new(hx - 14.0 * t, 0.0, 14.0),
        Vec3::new(0.0, hy - 14.0 * t, 14.0),
    ];
    let others = [
        (-Vec3::Z, 0.0),
        (Vec3::Z, 14.0),
        chamfer_plane([walls[0], Vec3::Z], tops[0], sizes[0]),
        chamfer_plane([walls[1], Vec3::Z], tops[1], sizes[1]),
    ];
    off_convex(walls, Vec3::new(hx, hy, 0.0), &others, r, n)
}

/// [`off_with`] 24 panels, and how far that is from 12's.
fn off_a_corner(draft: f64, sizes: [f64; 2], r: f64) -> (f64, f64) {
    let fine = off_with(draft, sizes, r, 24);
    (fine, (fine - off_with(draft, sizes, r, 12)).abs())
}

/// One ask: the edges at these points, chamfered or rounded.
#[derive(Clone)]
enum Ask {
    Chamfer(Vec<V>, f64),
    Round(Vec<V>, f64),
}

fn asks_of(b: &Brep, asks: &[Ask]) -> Vec<BlendAsk> {
    asks.iter()
        .map(|a| match a {
            Ask::Chamfer(p, d) => BlendAsk {
                edges: edges_at(b, p),
                size: Size::Chamfer(Chamfer::Equal(mm(*d))),
                section: Section::Chord,
            },
            Ask::Round(p, r) => BlendAsk {
                edges: edges_at(b, p),
                size: Size::Radius(mm(*r)),
                section: Section::Circle,
            },
        })
        .collect()
}

fn blended(b: &Brep, asks: &[Ask], proofs: Proofs, promote: bool) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promote);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &asks_of(b, asks), &BlendOptions::default(), &mut cx)
}

/// The rim's edges chamfered `sizes` (each pair of opposite edges alike) and `corners` of the
/// corner edges rounded `r`, in one blend: what the rounds take off (or, in a pocket, fill) is
/// the truth, in both orders of the asks and both proofs.
#[track_caller]
fn ends_on(draft: f64, sizes: [f64; 2], r: f64, corners: usize, pocket: bool) {
    let b = leaning_box(draft, pocket);
    let (rim, posts) = picks(draft, pocket);
    let chamfers = [
        Ask::Chamfer(vec![rim[1], rim[3]], sizes[0]),
        Ask::Chamfer(vec![rim[0], rim[2]], sizes[1]),
    ];
    let rounds = Ask::Round(posts[..corners].to_vec(), r);
    let [x, y] = chamfers.clone();
    let (corner, error) = off_a_corner(draft, sizes, r);
    let want = f64::from(u32::try_from(corners).unwrap()) * corner;
    for proofs in BOTH {
        let plain = blended(&b, &chamfers, proofs, true).unwrap().done.body;
        for asks in [
            [x.clone(), y.clone(), rounds.clone()],
            [rounds.clone(), x.clone(), y.clone()],
        ] {
            let what = format!("{draft} {sizes:?} {r} {corners} {pocket} {proofs:?}");
            let got = blended(&b, &asks, proofs, true).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let body = &got.done.body;
            sound(&what, body);
            let off = (vol(&plain) - vol(body)) * if pocket { -1.0 } else { 1.0 };
            assert!(
                (off - want).abs() < 1e-6 + 8.0 * error,
                "{what}: {off}, want {want}"
            );
            // a face for each round, and none between it and the chamfers
            assert_eq!(body.faces().len(), plain.faces().len() + corners, "{what}");
            assert!(got.fills().is_empty(), "{what}");
            // every face is named by the caller's own ask
            for m in &got.made {
                let edges = asks_of(&b, &asks)[m.ask()].edges.clone();
                assert!(edges.contains(&m.edge()), "{what}: {m:?}");
            }
        }
    }
}

/// The volumes worked out apart from this file, by another program.
#[test]
fn the_truth_is_the_reports() {
    for (draft, d, r, known) in [
        (25.0, 8.0, 1.0, 4.549_298),
        (5.0, 6.0, 1.0, 6.893_344),
        (25.0, 2.0, 1.0, 8.176_291),
    ] {
        let (corner, error) = off_a_corner(draft, [d, d], r);
        assert!(
            (4.0 * corner - known).abs() < 1e-6 + 4.0 * error,
            "{draft} {d}"
        );
    }
}

#[test]
fn a_round_ends_on_the_chamfers_it_runs_into() {
    ends_on(25.0, [8.0, 8.0], 1.0, 4, false);
    ends_on(5.0, [6.0, 6.0], 1.0, 4, false);
    ends_on(25.0, [2.0, 2.0], 1.0, 4, false);
    ends_on(0.0, [4.0, 4.0], 1.0, 1, false);
}

#[test]
fn a_round_ends_on_chamfers_of_unlike_sizes() {
    ends_on(5.0, [6.0, 4.0], 1.0, 4, false);
    ends_on(25.0, [3.0, 8.0], 2.0, 1, false);
}

/// Wider than the chamfers the round reaches the narrow face between them too.
#[test]
fn a_round_wider_than_the_chamfers_ends_on_them_and_the_face_between() {
    ends_on(5.0, [1.0, 1.0], 4.0, 1, false);
    ends_on(15.0, [2.0, 2.0], 5.0, 4, false);
}

#[test]
fn a_pocket_s_round_ends_on_its_floor_s_chamfers() {
    ends_on(25.0, [4.0, 4.0], 1.0, 4, true);
    ends_on(5.0, [6.0, 4.0], 1.0, 1, true);
}

/// What the four rounds took off `plain` to leave `got`, against the truth.
#[track_caller]
fn took(what: &str, plain: &Brep, got: &Brep, (corner, error): (f64, f64)) {
    sound(what, got);
    let off = vol(plain) - vol(got);
    let want = 4.0 * corner;
    assert!(
        (off - want).abs() < 1e-6 + 8.0 * error,
        "{what}: {off}, want {want}"
    );
}

#[test]
fn a_turned_and_moved_part_gives_the_same() {
    let (draft, d, r) = (25.0, 8.0, 1.0);
    let (rim, posts) = picks(draft, false);
    let turn =
        Affine::rotation(Point3::new(3.0, -7.0, 2.0), Vec3::new(1.0, 2.0, -0.5), 0.7).unwrap();
    let doc = Document::default();
    let mut edit = leaning_box(draft, false).edit();
    edit.transform(&turn, &doc).unwrap();
    let moved = edit.finish(&doc).map(|(b, _)| b).unwrap();
    let at = |p: &[V]| -> Vec<V> {
        p.iter()
            .map(|p| {
                let q = turn.apply(Point3::new(p[0], p[1], p[2]));
                [q.x, q.y, q.z]
            })
            .collect()
    };
    let asks = [Ask::Chamfer(at(&rim), d), Ask::Round(at(&posts), r)];
    for proofs in BOTH {
        let plain = blended(&moved, &asks[..1], proofs, true).unwrap().done.body;
        let got = blended(&moved, &asks, proofs, true).unwrap().done.body;
        took("moved", &plain, &got, off_a_corner(draft, [d, d], r));
    }
}

/// The faces written as NURBS surfaces, promoted or not: right between square walls; between
/// leaning ones a round on nets does not find where the chamfers' mitre crosses it, and the
/// one blend is refused by that name, as the round alone is on the chamfered body.
#[test]
fn on_nets_the_one_blend_answers_as_the_two_in_turn() {
    for (draft, d, r) in [(0.0, 4.0, 1.0), (25.0, 8.0, 1.0)] {
        let b = leaning_box(draft, false);
        let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
        let nets = nurbs_twin_of(&b, &faces).unwrap().body;
        let (rim, posts) = picks(draft, false);
        let asks = [Ask::Chamfer(rim.to_vec(), d), Ask::Round(posts.to_vec(), r)];
        for (proofs, promote) in BOTH.into_iter().flat_map(|p| [(p, true), (p, false)]) {
            let plain = blended(&nets, &asks[..1], proofs, promote)
                .unwrap()
                .done
                .body;
            let turn = blended(&plain, &asks[1..], proofs, promote);
            let got = blended(&nets, &asks, proofs, promote);
            if draft > 0.0 {
                for x in [turn, got] {
                    assert!(matches!(x, Err(InsertError::EndFaces { .. })), "{x:?}");
                }
            } else {
                let truth = off_a_corner(draft, [d, d], r);
                took("in turn", &plain, &turn.unwrap().done.body, truth);
                took("on nets", &plain, &got.unwrap().done.body, truth);
            }
        }
    }
}

/// What a round of `r` between two planes (outward unit normals and offsets) and a second one
/// between `others` two planes take off a convex body within the planes `within`, together:
/// each line along an edge, over the section between the round and its walls, clipped to the
/// body, less for the first round the piece the second one takes too ([`nodes`] of `n`).
fn off_both(
    first: [(Vec3, f64); 2],
    second: [(Vec3, f64); 2],
    within: &[(Vec3, f64)],
    r: f64,
    n: u32,
) -> f64 {
    let nodes = nodes(n);
    // the round's axis (a point, its direction)
    let axis = |[(n1, d1), (n2, d2)]: [(Vec3, f64); 2]| {
        let g = n1.dot(n2);
        let (a, b) = (d1 - r, d2 - r);
        let k = 1.0 - g * g;
        (
            n1 * ((a - g * b) / k) + n2 * ((b - g * a) / k),
            *n1.cross(n2).normalized().unwrap(),
        )
    };
    // the piece of `p + t along` within the planes, from `span`
    let clip = |p: Vec3, along: Vec3, planes: &[(Vec3, f64)], span: (f64, f64)| {
        planes.iter().fold(span, |(low, high), &(n, d)| {
            let (slope, room) = (n.dot(along), d - n.dot(p));
            if slope.abs() < 1e-12 {
                if room < -1e-12 {
                    (low, low)
                } else {
                    (low, high)
                }
            } else if slope > 0.0 {
                (low, high.min(room / slope))
            } else {
                (low.max(room / slope), high)
            }
        })
    };
    let (p2, along2) = axis(second);
    let [(m1, _), (m2, _)] = second;
    let g2 = m1.dot(m2);
    // between the second round's rails: past its axis on both sides
    let wedge = [m2 * g2 - m1, m1 * g2 - m2].map(|w| (w, w.dot(p2)));
    let taken_too = |p: Vec3, along: Vec3, span: (f64, f64)| {
        let (low, high) = clip(p, along, &wedge, span);
        if high <= low {
            return 0.0;
        }
        let square = |v: Vec3| v - along2 * v.dot(along2);
        let (v, l) = (square(p - p2), square(along));
        let (a, b, c) = (l.dot(l), v.dot(l), v.dot(v) - r * r);
        let disc = b * b - a * c;
        let inside = if disc > 0.0 {
            let root = disc.sqrt();
            (high.min((-b + root) / a) - low.max((-b - root) / a)).max(0.0)
        } else {
            0.0
        };
        high - low - inside
    };
    let mut sum = 0.0;
    for (walls, less) in [(first, true), (second, false)] {
        let (at, along) = axis(walls);
        let [(n1, _), (n2, _)] = walls;
        let wide = fmath::acos(n1.dot(n2));
        let side = (n2 - n1 * n1.dot(n2)).normalized().unwrap();
        for half in 0..2 {
            for &(x, w) in &nodes {
                let f = wide / 2.0 * (f64::from(half) + x);
                let out = r / fmath::cos(if half == 0 { f } else { wide - f });
                for &(y, g) in &nodes {
                    let q = r + (out - r) * y;
                    let p = at + (n1 * fmath::cos(f) + side * fmath::sin(f)) * q;
                    let span = clip(p, along, within, (-1e3, 1e3));
                    let mut length = (span.1 - span.0).max(0.0);
                    if less && length > 0.0 {
                        length -= taken_too(p, along, span);
                    }
                    sum += w * wide / 2.0 * g * (out - r) * q * length;
                }
            }
        }
    }
    sum
}

/// What the rounds `r` of the rim edge at x and the corner edge beside it take off
/// [`leaning_box`] with the rim edge at y chamfered `d` back, and how far 16 panels are from 32.
fn off_two(draft: f64, d: f64, r: f64) -> (f64, f64) {
    let a = draft.to_radians();
    let (s, c, t) = (fmath::sin(a), fmath::cos(a), fmath::tan(a));
    let (hx, hy) = (25.0 + 18.0 * t, 15.0 + 18.0 * t);
    let (x, y, top) = (
        (Vec3::new(c, 0.0, s), c * hx),
        (Vec3::new(0.0, -c, s), c * hy),
        (Vec3::Z, 14.0),
    );
    let within = [
        x,
        y,
        top,
        (Vec3::new(-c, 0.0, s), c * hx),
        (Vec3::new(0.0, c, s), c * hy),
        (-Vec3::Z, 0.0),
        chamfer_plane([y.0, top.0], Vec3::new(0.0, 14.0 * t - hy, 14.0), d),
    ];
    let fine = off_both([x, top], [x, y], &within, r, 32);
    (
        fine,
        (fine - off_both([x, top], [x, y], &within, r, 16)).abs(),
    )
}

/// Worked out apart from this file, by another program.
#[test]
fn the_truth_of_two_rounds_is_the_reports() {
    for (draft, d, r, known) in [
        (25.0, 8.0, 1.0, 2.969_662),
        (5.0, 6.0, 1.0, 6.104_621),
        (0.0, 4.0, 1.0, 7.821_536),
        (25.0, 2.0, 1.0, 4.295_439),
        (5.0, 1.0, 4.0, 127.127_243),
        (15.0, 5.0, 5.0, 129.702_361),
        (0.0, 0.3, 0.5, 2.335_126),
    ] {
        let (off, error) = off_two(draft, d, r);
        assert!(
            (off - known).abs() < 1e-5 + error,
            "{draft} {d} {r}: {off} {error}"
        );
    }
}

/// The rim edge at y chamfered `d`, the rim edge at x and the corner edge between them rounded
/// `r`, in one blend: what the rounds take off (or, in a pocket, fill) is the truth, one face
/// each, in both orders of the picks and both proofs, and the body is the one the chamfer first
/// and then both rounds give, to the last digit.
#[track_caller]
fn both_end_on(draft: f64, d: f64, r: f64, pocket: bool) {
    let b = leaning_box(draft, pocket);
    let (rim, posts) = picks(draft, pocket);
    let (want, error) = off_two(draft, d, r);
    let want = if pocket { -want } else { want };
    for proofs in BOTH {
        let chamfer = Ask::Chamfer(vec![rim[0]], d);
        let plain = blended(&b, std::slice::from_ref(&chamfer), proofs, true)
            .unwrap()
            .done
            .body;
        let what = format!("{draft} degrees, chamfer {d}, rounds {r}, {proofs:?}");
        for (last, picked) in [[rim[1], posts[0]], [posts[0], rim[1]]]
            .into_iter()
            .enumerate()
        {
            let rounds = Ask::Round(picked.to_vec(), r);
            let turn = blended(&plain, std::slice::from_ref(&rounds), proofs, true)
                .unwrap()
                .done
                .body;
            let mut asks = vec![chamfer.clone()];
            asks.insert(last, rounds);
            let got = blended(&b, &asks, proofs, true)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .done
                .body;
            sound(&what, &got);
            assert_eq!(got.faces().count(), plain.faces().count() + 2, "{what}");
            let took = vol(&plain) - vol(&got);
            assert!(
                (took - want).abs() < 1e-5 + 8.0 * error,
                "{what}: {took}, want {want}"
            );
            assert!(same_body(&got, &turn), "{what}");
        }
    }
}

/// Row `PF8825`: two rounds and a chamfer at one corner. One patch through their crossings
/// stood out past the chamfer's plane at every size, and at 25 degrees with a chamfer of 8 the
/// blend put 4.267 mm3 on where the rounds take 2.970 off.
#[test]
fn two_rounds_end_on_a_chamfer_at_every_size() {
    for (draft, d, r) in [
        (0.0, 0.1, 0.5),
        (0.0, 0.3, 0.5),
        (0.0, 4.0, 1.0),
        (0.0, 1.0, 2.0),
        (5.0, 6.0, 1.0),
        (5.0, 1.0, 4.0),
        (15.0, 5.0, 5.0),
        (25.0, 8.0, 1.0),
    ] {
        both_end_on(draft, d, r, false);
    }
}

#[test]
fn two_rounds_end_on_a_chamfer_of_a_pocket_s_floor() {
    both_end_on(0.0, 1.5, 1.0, true);
    both_end_on(15.0, 5.0, 1.0, true);
}

/// In a pocket, rounds larger than the chamfer run past it along the walls' own edge. One of
/// them alone is refused there on the chamfered body (row `PF9000`), and so are both in one blend,
/// by the same name.
#[test]
fn rounds_past_a_smaller_chamfer_of_a_pocket_s_floor_are_refused() {
    let b = leaning_box(0.0, true);
    let (rim, posts) = picks(0.0, true);
    let chamfer = Ask::Chamfer(vec![rim[0]], 0.3);
    let rounds = Ask::Round(vec![rim[1], posts[0]], 0.5);
    for proofs in BOTH {
        let plain = blended(&b, std::slice::from_ref(&chamfer), proofs, true)
            .unwrap()
            .done
            .body;
        for (on, asks) in [
            (&plain, vec![Ask::Round(vec![rim[1]], 0.5)]),
            (&plain, vec![rounds.clone()]),
            (&b, vec![chamfer.clone(), rounds.clone()]),
        ] {
            let got = blended(on, &asks, proofs, true);
            assert!(
                matches!(
                    got,
                    Err(InsertError::Unrolled {
                        why: RollWhy::Concave,
                        ..
                    })
                ),
                "{proofs:?}: {got:?}"
            );
        }
    }
}

/// The faces written as NURBS surfaces: right, or refused by the name the rounds alone are
/// refused by on the chamfered body.
#[test]
fn on_nets_two_rounds_answer_as_in_turn() {
    for (draft, d, r, builds) in [(0.0, 2.0, 0.5, true), (25.0, 2.0, 2.0, false)] {
        let b = leaning_box(draft, false);
        let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
        let b = nurbs_twin_of(&b, &faces).unwrap().body;
        let (rim, posts) = picks(draft, false);
        let asks = [
            Ask::Chamfer(vec![rim[0]], d),
            Ask::Round(vec![rim[1], posts[0]], r),
        ];
        let (want, error) = off_two(draft, d, r);
        for proofs in BOTH {
            let plain = blended(&b, &asks[..1], proofs, true).unwrap().done.body;
            let turn = blended(&plain, &asks[1..], proofs, true);
            let one = blended(&b, &asks, proofs, true);
            assert_eq!(one.is_ok(), builds, "{draft} {proofs:?}");
            match (one, turn) {
                (Ok(one), Ok(turn)) => {
                    let took = vol(&plain) - vol(&one.done.body);
                    assert!(
                        (took - want).abs() < 1e-5 + 8.0 * error,
                        "{proofs:?}: {took}"
                    );
                    assert!(same_body(&one.done.body, &turn.done.body), "{proofs:?}");
                }
                (one, turn) => assert_eq!(
                    one.err().map(|e| core::mem::discriminant(&e)),
                    turn.err().map(|e| core::mem::discriminant(&e)),
                    "{draft} {proofs:?}"
                ),
            }
        }
    }
}

/// A pyramid 20 by 20 and 10 high: two of the four edges at its tip chamfered, one rounded, one
/// left sharp.
#[test]
fn a_round_between_chamfers_at_a_tip_with_a_sharp_edge_ends_on_them() {
    let mut b = block([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0]);
    // each side falls 1 in 1 from the tip
    for out in [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]] {
        let f = frame([0.0; 3], [out[1], -out[0], 0.0], [out[0], out[1], 0.0]);
        let over = polygon(&[[-2.0, 12.0], [20.0, -10.0], [20.0, 12.0]]);
        b = cut(&b, &extrude_in(&f, over, vec![], -20.0, 20.0));
    }
    let side = |x: f64, y: f64| *Vec3::new(x, y, 1.0).normalized().unwrap();
    let sides = [
        side(1.0, 0.0),
        side(0.0, 1.0),
        side(-1.0, 0.0),
        side(0.0, -1.0),
    ];
    let tip = Vec3::new(0.0, 0.0, 10.0);
    // the edge between sides k and k + 1 (mod 4)
    let at = |k: usize| {
        [
            [5.0, 5.0, 5.0],
            [-5.0, 5.0, 5.0],
            [-5.0, -5.0, 5.0],
            [5.0, -5.0, 5.0],
        ][k]
    };
    let cham = |k: usize| chamfer_plane([sides[k], sides[(k + 1) % 4]], tip, 1.0);
    for chamfered in [[1, 3], [1, 2]] {
        let others = [
            (-Vec3::Z, 0.0),
            (sides[2], sides[2].dot(tip)),
            (sides[3], sides[3].dot(tip)),
            cham(chamfered[0]),
            cham(chamfered[1]),
        ];
        let off = |n: u32| {
            off_convex(
                [sides[0], sides[1]],
                Vec3::new(10.0, 10.0, 0.0),
                &others,
                0.5,
                n,
            )
        };
        let (want, error) = (off(24), (off(24) - off(12)).abs());
        let asks = [
            Ask::Chamfer(chamfered.map(at).to_vec(), 1.0),
            Ask::Round(vec![at(0)], 0.5),
        ];
        for proofs in BOTH {
            let plain = blended(&b, &asks[..1], proofs, true).unwrap().done.body;
            let got = blended(&b, &asks, proofs, true).unwrap().done.body;
            sound("tip", &got);
            let took = vol(&plain) - vol(&got);
            assert!(
                (took - want).abs() < 1e-6 + 8.0 * error,
                "{chamfered:?} {proofs:?}: {took}, want {want}"
            );
        }
    }
}

/// Half a cylinder of radius 10 and height 10, the flat side's top edge and the rim's arc
/// chamfered 1, the upright between them rounded 0.5: the ball touches the flat side and the
/// cylinder from within, and the upright's lines end on the chamfer's plane or its cone.
#[test]
fn a_round_beside_a_cylinder_ends_on_its_rim_s_chamfer() {
    let whole = cylinder([0.0; 3], [0.0, 0.0, 1.0], 10.0, 10.0);
    let b = common(&whole, &block([0.0, -20.0, -1.0], [20.0, 40.0, 12.0]));
    let r = 0.5;
    let near = fmath::sin_cos(1.45);
    let asks = [
        Ask::Chamfer(
            vec![[0.0, 0.0, 10.0], [10.0 * near.1, 10.0 * near.0, 10.0]],
            1.0,
        ),
        Ask::Round(vec![[0.0, 10.0, 5.0]], r),
    ];
    // the ball's centre in plan, and the turn from its foot on the flat side to that on the
    // cylinder; the line out at an angle leaves by the one or the other
    let (cx, cy) = (r, ((10.0 - r) * (10.0 - r) - r * r).sqrt());
    let wide = PI / 2.0 + fmath::asin(cx / (10.0 - r));
    let leaves = |ux: f64, uy: f64| {
        let flat = if ux < 0.0 { -cx / ux } else { f64::INFINITY };
        let half = cx * ux + cy * uy;
        let round = (half * half + 100.0 - cx * cx - cy * cy).sqrt() - half;
        flat.min(round)
    };
    // the corner's own direction, where the two change over
    let split = {
        let (dx, dy) = (cx, 10.0 - cy);
        PI / 2.0 - fmath::acos(dy / fmath::hypot(dx, dy))
    };
    let truth = |n: u32| {
        let nodes = nodes(n);
        let mut sum = 0.0;
        for [from, to] in [[0.0, split], [split, wide]] {
            for &(x, w) in &nodes {
                let f = from + (to - from) * x;
                let (ux, uy) = (-fmath::cos(f), fmath::sin(f));
                let out = leaves(ux, uy);
                for &(y, g) in &nodes {
                    let q = r + (out - r) * y;
                    let (px, py) = (cx + ux * q, cy + uy * q);
                    let back = px.min(10.0 - fmath::hypot(px, py));
                    sum += w * (to - from) * g * (out - r) * q * (10.0 - (1.0 - back).max(0.0));
                }
            }
        }
        sum
    };
    let (want, error) = (truth(24), (truth(24) - truth(12)).abs());
    for proofs in BOTH {
        let plain = blended(&b, &asks[..1], proofs, true).unwrap().done.body;
        let got = blended(&b, &asks, proofs, true).unwrap().done.body;
        sound("half round", &got);
        let took = vol(&plain) - vol(&got);
        assert!(
            (took - want).abs() < 1e-5 + 8.0 * error,
            "{proofs:?}: {took}, want {want}"
        );
    }
}

/// A round that leaves nothing of its walls is refused by name, never built wrong.
#[test]
fn a_round_too_large_beside_the_chamfers_is_refused() {
    let b = leaning_box(5.0, false);
    let (rim, posts) = picks(5.0, false);
    for proofs in BOTH {
        let asks = [
            Ask::Chamfer(rim.to_vec(), 4.0),
            Ask::Round(posts.to_vec(), 40.0),
        ];
        let got = blended(&b, &asks, proofs, true);
        assert!(got.is_err());
    }
}

/// Whether two bodies are one to the last digit: their faces' surfaces, their edges' curves and
/// their vertices, in any order.
fn same_body(a: &Brep, b: &Brep) -> bool {
    let say = |x: &Brep| {
        let mut all: Vec<String> = x.faces().map(|f| format!("{:?}", f.surface())).collect();
        all.extend(x.edges().map(|e| format!("{:?}", e.shape())));
        all.extend(x.vertices().map(|v| format!("{:?}", v.point())));
        all.sort_unstable();
        all
    };
    say(a) == say(b)
}
