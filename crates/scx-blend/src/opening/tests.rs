// Written for solidcorex. Apache-2.0.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::convert::Infallible;

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, Edge, EdgeId, EdgeShape, FaceId};
use scx_curve::{Curve, Line};
use scx_make::Span;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment};

use super::{Bound, Seen, bound, comes_past, other_foot};

/// The plane of the body's face.
fn plane_of(body: &Brep, face: FaceId) -> scx_surface::Plane {
    let scx_surface::Surface::Plane(plane) = body.face(face).unwrap().surface() else {
        panic!("no plane");
    };
    *plane
}

/// The outline of straight sides through `ring`.
fn sides_of(ring: &[[f64; 2]]) -> Vec<Segment> {
    let n = ring.len();
    let p = |i: usize| Point2::new(ring[i % n][0], ring[i % n][1]);
    (0..n).map(|i| Segment::line(p(i), p(i + 1))).collect()
}

/// The plate of outline `outer`, its face at the top, and the edges of that face by the outline's
/// sides.
fn plate(outer: Vec<Segment>) -> (Brep, FaceId, Vec<EdgeId>) {
    let doc = Document::default();
    let at: Vec<[Point2; 2]> = outer.iter().map(|s| [s.start(), s.end()]).collect();
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
    let mut plain = PlainCx::new();
    let made = scx_make::extrude(&region, &Frame::WORLD, span, &mut plain.cx(&doc));
    let body = made.unwrap().body;
    let sides: Vec<EdgeId> = at
        .into_iter()
        .map(|ends| {
            let ends = ends.map(|q| Point3::new(q.x, q.y, 5.0));
            let on = |e: &Edge<'_>| {
                let at = [e.start().point(), e.end().point()];
                ends.iter()
                    .all(|q| at.iter().any(|a| (*a - *q).length() < 1e-9))
            };
            body.edges().find(on).unwrap().id()
        })
        .collect();
    let top = body
        .edge(sides[0])
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|&f| scx_bodyq::outward_plane(&body, f).unwrap().outward.z > 0.5)
        .unwrap();
    (body, top, sides)
}

/// The segment mirrored across the first axis.
fn mirrored(s: &Segment) -> Segment {
    let m = |p: Point2| Point2::new(p.x, -p.y);
    match *s {
        Segment::Cubic { start, c1, c2, end } => Segment::Cubic {
            start: m(start),
            c1: m(c1),
            c2: m(c2),
            end: m(end),
        },
        Segment::Line { start, end } => Segment::line(m(start), m(end)),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => Segment::arc(m(centre), m(start), m(end), sense.reversed()),
        _ => panic!("no mirror image of {s:?}"),
    }
}

/// What the feet `feet` (sides of the outline, from the pick's end on) do past the end of side 0,
/// `reach` deep: the feet that bound the opening, and whether all; `None` where they go round.
/// The same on the outline mirrored, which its loop runs the other way. An outer `None` where
/// neither is established.
#[allow(clippy::option_option)]
fn read(ring: &[Segment], feet: &[usize], reach: f64) -> Option<Option<(usize, bool)>> {
    let [a, b] = both(ring, feet, reach).map(|found| {
        found.map(|b| match b {
            Bound::Across { feet, whole, .. } => Some((feet.len(), whole)),
            Bound::Around => None,
        })
    });
    assert_eq!(a, b);
    a
}

/// How far past the plane [`bound`] says the walls stand that end the blend, on the outline and on
/// it mirrored; the outer `None` where no walls end it.
#[allow(clippy::option_option)]
fn how_far(ring: &[Segment], feet: &[usize], reach: f64) -> [Option<Option<f64>>; 2] {
    both(ring, feet, reach).map(|found| match found? {
        Bound::Across { past, .. } => Some(past),
        Bound::Around => None,
    })
}

/// [`bound`] past the end of side 0 of the outline, and of it mirrored.
fn both(ring: &[Segment], feet: &[usize], reach: f64) -> [Option<Bound>; 2] {
    [false, true].map(|flip| {
        let ring = ring.iter();
        let ring = ring.map(|s| if flip { mirrored(s) } else { *s }).collect();
        let (body, face, sides) = plate(ring);
        let mine: Vec<EdgeId> = feet.iter().map(|&i| sides[i]).collect();
        let is_foot = |e| Ok::<_, Infallible>(mine.contains(&e));
        let plane = plane_of(&body, face);
        let found = bound(
            &body,
            (face, &plane),
            [mine[0], sides[0]],
            reach,
            1e-5,
            is_foot,
        )
        .unwrap();
        if let Some(Bound::Across { feet, .. }) = &found {
            assert_eq!(*feet, mine[..feet.len()]);
        }
        found
    })
}

/// [`read`] of straight sides, where it must be known.
fn over(ring: &[[f64; 2]], feet: &[usize], reach: f64) -> Option<(usize, bool)> {
    read(&sides_of(ring), feet, reach).unwrap()
}

/// The ceiling of a window 3 deep: its sides from 15 at slope `m` to 1 in, then at slope `-k`.
fn window(m: f64, k: f64) -> [[f64; 2]; 6] {
    let (at, end) = (15.0 + m, 15.0 + m - 2.0 * k);
    [
        [0.0, -15.0],
        [0.0, 15.0],
        [1.0, at],
        [3.0, end],
        [3.0, -end],
        [1.0, -at],
    ]
}

/// t2's window (sides at -1, corners drawing back at 1.25) and its neighbours through the slope
/// where the run's two ends stand square: each side comes to the far edge, so it bounds the opening.
#[test]
fn a_side_that_comes_to_the_far_edge_bounds_the_opening() {
    for k in [0.3, -0.5, -0.99, -1.0, -1.01, -1.25, -3.0] {
        for reach in [3.2, 5.0] {
            let ring = window(-1.0, k);
            assert_eq!(over(&ring, &[1, 2], reach), Some((2, true)), "{k} {reach}");
            // from the edge's other end
            let turned: Vec<[f64; 2]> = [1, 0, 5, 4, 3, 2].iter().map(|&i| ring[i]).collect();
            assert_eq!(over(&turned, &[1, 2], reach), Some((2, true)));
        }
    }
    // a corner that turns square, and a far edge that is not along the picked one
    let rebate = [
        [0.0, -15.0],
        [0.0, 15.0],
        [1.0, 15.0],
        [1.0, 20.0],
        [3.0, 20.0],
        [3.5, -15.0],
    ];
    assert_eq!(over(&rebate, &[1, 2, 3], 5.0), Some((3, true)));
    // a far side in two edges, the first running back along the picked edge
    let bent = [
        [0.0, -15.0],
        [0.0, 15.0],
        [1.0, 15.0],
        [3.0, 18.0],
        [3.2, 16.0],
        [3.2, -15.0],
    ];
    assert_eq!(over(&bent, &[1, 2], 5.0), Some((2, true)));
}

/// Row `PF6593` (t2, 1251C): how far past the plane the walls stand is read no deeper than the
/// blend is. The side goes from (1, 15) to (3, 15 + 2 k), so at depth `r` it is `k (r - 1)` past:
/// 5 at 2 deep for `k = 5`, where a depth `2^-17` greater gives 5.000038. The same from either
/// end of the edge, with the side divided at 2, and however steep it is there.
#[test]
fn how_far_past_the_plane_the_walls_stand_is_read_as_deep_as_the_blend_is() {
    for k in [5.0, 500.0, 5e3] {
        for r in [1.5, 2.0, 2.5, 3.0, 5.0] {
            let want = k * (f64::min(r, 3.0) - 1.0);
            let whole = window(0.0, -k).to_vec();
            let mut parted = whole.clone();
            parted.insert(3, [2.0, 15.0 + k]);
            let turned = [1, 0, 5, 4, 3, 2].map(|i: usize| whole[i]).to_vec();
            for (ring, feet) in [
                (whole, vec![1, 2]),
                (turned, vec![1, 2]),
                (parted, vec![1, 2, 3]),
            ] {
                for past in how_far(&sides_of(&ring), &feet, r) {
                    let past = past.unwrap().unwrap();
                    assert!((past - want).abs() <= 1e-5, "{k} {r}: {past} for {want}");
                }
            }
        }
    }
    // a side that draws back stands nowhere past it, and a post's round foot, of radius 3 about
    // (1, 13), is as far past as where the blend's depth meets it
    assert_eq!(
        how_far(&sides_of(&window(0.0, 1.0)), &[1, 2], 2.0),
        [Some(Some(0.0)); 2]
    );
    let p = Point2::new;
    let (from, to) = (p(1.0, 10.0), p(1.0, 16.0));
    let (ring, feet) = posted(&[Segment::arc(p(1.0, 13.0), from, to, Sense::Forward)]);
    for past in how_far(&ring, &feet, 3.5) {
        let want = 3.0 - 2.75_f64.sqrt();
        assert!((past.unwrap().unwrap() - want).abs() <= 1e-5, "{past:?}");
    }
}

/// How far past is not said where it is not established: a foot that is as deep as the blend to a
/// rounding over a length of it (t2, 1255Z), alone or after another.
#[test]
fn how_far_past_the_plane_is_not_said_where_it_is_not_established() {
    let v = Vec3::new;
    let seen = Seen {
        from: Point3::new(0.0, 0.0, 0.0),
        into: v(1.0, 0.0, 0.0),
        away: v(0.0, 1.0, 0.0),
    };
    let said = |feet: &[[[f64; 2]; 2]], reach: f64| {
        let curves: Vec<Curve> = feet.iter().map(|f| nurbs(1, f)).collect();
        let run: Vec<_> = curves.iter().map(|c| (c, [0.0, 1.0])).collect();
        let met: Vec<bool> = feet
            .iter()
            .map(|[_, [x, y]]| seen.as_deep(Point3::new(*x, *y, 0.0), reach))
            .collect();
        seen.farthest(&run, &met, reach, 1e-5).by
    };
    let near = |by: Option<f64>, want: f64| by.is_some_and(|by| (by - want).abs() <= 1e-5);
    let slant = [[1.0, 0.0], [3.0, 10.0]];
    assert!(near(said(&[slant], 2.0), 5.0));
    assert!(near(said(&[slant], 3.5), 10.0));
    // as deep at 1/3, 4 past; from its start on no number tells it from the depth asked
    let level = [[2.0_f64.next_down(), 1.0], [2.0_f64.next_up(), 10.0]];
    assert_eq!(said(&[level], 2.0), None);
    // a vertex just as deep ends the run there, whatever follows; one a rounding short does not
    let to = |x: f64| [[1.0, 0.0], [x, 5.0]];
    let on = |x: f64, y: f64| [[x, 5.0], [x, y]];
    assert!(near(said(&[to(2.0), on(2.0, 25.0)], 2.0), 5.0));
    let less = 2.0_f64.next_down();
    assert_eq!(said(&[to(less), on(less, 25.0)], 2.0), None);
    // and the next foot goes deeper at once
    assert!(near(
        said(&[to(less), [[less, 5.0], [3.0, 10.0]]], 2.0),
        5.0
    ));
}

/// The same through [`bound`] (t2, 1257Y): a cubic foot from `4 u` short of the depth asked to `3 u`
/// short, `u = 1e-7`, never so deep but not told so while whole, and a straight one after it that
/// gets there halfway. The run is read on to that: 10 past, not the 5 the cubic ends at.
#[test]
fn how_far_past_the_plane_is_read_on_after_a_foot_proved_less_deep() {
    let p = Point2::new;
    let x = |k: f64| 2.0 + k * 1e-7;
    let mut ring = sides_of(&[[0.0, -15.0], [0.0, 0.0], [x(-4.0), 0.0]]);
    ring.pop();
    let [from, to] = [p(x(-4.0), 0.0), p(x(-3.0), 5.0)];
    let c = [p(x(1.0), 5.0 / 3.0), p(x(-4.0), 10.0 / 3.0)];
    ring.push(Segment::cubic(from, c[0], c[1], to));
    let rest = [
        to,
        p(x(3.0), 15.0),
        p(6.0, 15.0),
        p(6.0, -15.0),
        p(0.0, -15.0),
    ];
    ring.extend(rest.windows(2).map(|w| Segment::line(w[0], w[1])));
    for past in how_far(&ring, &[1, 2, 3], 2.0) {
        let past = past.unwrap().unwrap();
        assert!((past - 10.0).abs() <= 1e-5, "{past}");
    }
}

/// A run that goes off at the side (a step) or comes back to the front (a post) bounds nothing
/// behind it; a blend no deeper than its first foot does not reach there.
#[test]
fn a_step_and_a_post_are_gone_round() {
    for out in [16.0, 25.0, 28.0, 30.0] {
        let step = [
            [0.0, -15.0],
            [0.0, 15.0],
            [1.0, 15.0],
            [1.0, 30.0],
            [3.0, out],
            [3.0, -15.0],
        ];
        // (however the part's end leans, no wall stands past the plane behind the step)
        assert_eq!(over(&step, &[1, 2], 5.0), None, "{out}");
        assert_eq!(over(&step, &[1, 2], 0.9), Some((1, false)));
    }
    let post = [
        [0.0, 0.0],
        [0.0, 10.0],
        [1.0, 10.0],
        [1.0, 12.0],
        [0.0, 12.0],
        [0.0, 20.0],
        [3.0, 20.0],
        [3.0, 0.0],
    ];
    assert_eq!(over(&post, &[1, 2, 3], 5.0), None);
    assert_eq!(over(&post, &[1, 2, 3], 0.9), Some((1, false)));
}

/// The ceiling round a post whose foot, from (1, 10) to (1, 16), is `foot`, 1 to 3 its sides.
fn posted(foot: &[Segment]) -> (Vec<Segment>, Vec<usize>) {
    let p = Point2::new;
    let mut ring = sides_of(&[[0.0, 0.0], [0.0, 10.0], [1.0, 10.0]]);
    ring.pop();
    ring.extend_from_slice(foot);
    let rest = [
        [1.0, 16.0],
        [0.0, 16.0],
        [0.0, 20.0],
        [6.0, 20.0],
        [6.0, 0.0],
        [0.0, 0.0],
    ];
    let line = |w: &[[f64; 2]]| Segment::line(p(w[0][0], w[0][1]), p(w[1][0], w[1][1]));
    ring.extend(rest.windows(2).map(line));
    (ring, (1..=foot.len() + 2).collect())
}

/// t2's post: its foot goes 4 deep and comes back, as a cubic and as a half circle of radius 3
/// about (1, 13), whole and divided on the way down and up. A blend 3.5 deep ends on it, the foot
/// as far as it is so deep; one 4.5 deep, or 4 and more than `tol`, goes round it. No vertex on
/// the way changes that.
#[test]
fn a_post_s_foot_that_leads_back_is_read_whole_however_it_is_divided() {
    let p = Point2::new;
    // (its end legs lean by 0.05: a region takes no cubic that turns a whole half turn)
    let cubic = Segment::cubic(p(1.0, 10.0), p(5.0, 10.05), p(5.0, 15.95), p(1.0, 16.0));
    let arc = Segment::arc(p(1.0, 13.0), p(1.0, 10.0), p(1.0, 16.0), Sense::Forward);
    for foot in [cubic, arc] {
        let mut kept = vec![vec![foot]];
        for s in [0.05, 0.3, 0.38, 0.4, 0.5, 0.6, 0.7, 0.95] {
            let (a, b) = foot.split_at(s).unwrap();
            kept.push(vec![a, b]);
            let (c, d) = b.split_at(0.5).unwrap();
            kept.push(vec![a, c, d]);
        }
        for pieces in kept {
            let (ring, feet) = posted(&pieces);
            for reach in [3.5, 3.9] {
                let found = read(&ring, &feet, reach);
                let Some(Some((n, whole))) = found else {
                    panic!("{reach} {pieces:?}: {found:?}");
                };
                assert!(!whole && (2..=pieces.len() + 1).contains(&n), "{pieces:?}");
            }
            for reach in [4.5, 4.0 + 5e-5] {
                assert_eq!(read(&ring, &feet, reach), Some(None), "{reach} {pieces:?}");
            }
        }
    }
}

/// The kept part of a foot that leads back ends where it is as deep as the blend is: the same
/// point whole and divided short of it.
#[test]
fn a_foot_that_leads_back_is_kept_as_far_as_the_blend_is_deep() {
    let p = Point2::new;
    let arc = Segment::arc(p(1.0, 13.0), p(1.0, 10.0), p(1.0, 16.0), Sense::Forward);
    let (a, b) = arc.split_at(0.2).unwrap();
    for pieces in [vec![arc], vec![a, b]] {
        let (ring, feet) = posted(&pieces);
        let (body, face, sides) = plate(ring);
        let mine: Vec<EdgeId> = feet.iter().map(|&i| sides[i]).collect();
        let is_foot = |e| Ok::<_, Infallible>(mine.contains(&e));
        let plane = plane_of(&body, face);
        let found = bound(
            &body,
            (face, &plane),
            [mine[0], sides[0]],
            3.5,
            1e-5,
            is_foot,
        )
        .unwrap();
        let Some(Bound::Across {
            feet,
            until: Some(until),
            ..
        }) = found
        else {
            panic!("{found:?}");
        };
        let last = body.edge(*feet.last().unwrap()).unwrap();
        let EdgeShape::Curve { curve, .. } = last.shape() else {
            panic!("{last:?}");
        };
        // 3.5 deep on the way in: (3.5, 13 - sqrt(9 - 2.5^2))
        let want = Point3::new(3.5, 13.0 - 2.75_f64.sqrt(), 5.0);
        let near = [until.min(), until.max()].map(|t| (curve.point(t) - want).length());
        assert!(near[0].min(near[1]) < 1e-5, "{near:?}");
    }
}

/// Behind the walls, by no more of the blend's depth than they take past the plane, or by more:
/// both sides of equality, walls to 2 deep that leave the plane at 1 and a back `more` behind.
#[test]
fn the_walls_end_it_as_far_behind_them_as_they_take() {
    let back = |more: f64| {
        [
            [0.0, -15.0],
            [0.0, 15.0],
            [1.0, 15.0],
            [2.0, 16.5],
            [2.0 + more, 15.5],
            [2.0 + more, -15.0],
        ]
    };
    let walls = Some(Some((2, true)));
    for more in [0.25, 0.9, 1.0 - 1e-4] {
        assert_eq!(read(&sides_of(&back(more)), &[1, 2], 5.0), walls, "{more}");
    }
    for more in [1.0 + 1e-4, 1.1, 2.0] {
        assert_eq!(read(&sides_of(&back(more)), &[1, 2], 5.0), None, "{more}");
    }
    // the blend's own depth is what counts, not the back's
    assert_eq!(read(&sides_of(&back(2.0)), &[1, 2], 2.9), walls);
}

/// A run that takes about `2 tol` of the depth past the plane with as much behind it: the walls,
/// where the depth behind them is `2 tol` or less, the plane, where only what they take is. The
/// two answers meet with no refusal between, and part over that sliver alone.
#[test]
fn a_run_and_a_back_of_two_tolerances_are_decided_by_the_back_first() {
    let tol = 1e-5;
    let step = |walled: f64, bare: f64| {
        [
            [0.0, -15.0],
            [0.0, 15.0],
            [1.0, 15.0],
            [1.0 + walled, 20.0],
            [1.0 + walled + bare, 25.0],
            [1.0 + walled + bare, -15.0],
        ]
    };
    let at = |w: f64, b: f64| read(&sides_of(&step(w * tol, b * tol)), &[1, 2], 5.0);
    assert_eq!(at(1.0, 1.0), Some(Some((2, true))));
    assert_eq!(at(2.5, 1.5), Some(Some((2, true))));
    assert_eq!(at(1.0, 3.0), Some(None));
    assert_eq!(at(1.0, 1e5), Some(None));
    // as much of both, out past where the walls stand: neither
    assert_eq!(at(4.0, 4.0), None);
}

/// t2's window: feet to 1 deep square, then to (3, 18), and the part's back from there.
fn backed(back: &[Segment]) -> Vec<Segment> {
    let p = Point2::new;
    let last = back[back.len() - 1].end();
    let mut ring = vec![
        Segment::line(p(0.0, -15.0), p(0.0, 15.0)),
        Segment::line(p(0.0, 15.0), p(1.0, 15.0)),
        Segment::line(p(1.0, 15.0), p(3.0, 18.0)),
    ];
    ring.extend_from_slice(back);
    ring.push(Segment::line(last, p(0.0, -15.0)));
    ring
}

/// The back behind a window's walls, whole or in pieces: the walls end the opening however it is
/// divided, and whichever way its first piece leans.
#[test]
fn a_back_divided_into_faces_is_the_same_back() {
    let p = Point2::new;
    let want = Some(Some((2, true)));
    // the quadratic (3, 18), (3.25, 18), (3.25, -15), its part from `a` to `b` as a cubic
    let at = |t: f64| [3.0 + 0.5 * t - 0.25 * t * t, 18.0 - 33.0 * t * t];
    let slope = |t: f64| [0.5 - 0.5 * t, -66.0 * t];
    let part = |a: f64, b: f64| {
        let (q, r, u, v, w) = (at(a), at(b), slope(a), slope(b), (b - a) / 3.0);
        Segment::Cubic {
            start: p(q[0], q[1]),
            c1: p(q[0] + u[0] * w, q[1] + u[1] * w),
            c2: p(r[0] - v[0] * w, r[1] - v[1] * w),
            end: p(r[0], r[1]),
        }
    };
    let cut = 1.0 / 128.0;
    for back in [vec![part(0.0, 1.0)], vec![part(0.0, cut), part(cut, 1.0)]] {
        assert_eq!(read(&backed(&back), &[1, 2], 5.0), want);
    }
    for w in [17.749, 17.75, 17.751, 17.0, 18.0] {
        let line = |a: [f64; 2], b: [f64; 2]| Segment::line(p(a[0], a[1]), p(b[0], b[1]));
        let back = [line([3.0, 18.0], [3.25, w]), line([3.25, w], [3.25, -15.0])];
        assert_eq!(read(&backed(&back), &[1, 2], 5.0), want, "{w}");
    }
}

/// A foot that goes on in the edge's own line, as where a rim touches a wall: round a corner back
/// to the edge the run bounds the face, and so where it comes to the far side.
#[test]
fn a_foot_in_the_edge_s_own_line_is_read_along_it() {
    let pocket = [[0.0, -15.0], [0.0, 15.0], [0.0, 25.0], [3.0, 0.0]];
    assert_eq!(over(&pocket, &[1, 2, 3], 5.0), Some((3, true)));
    let far = [
        [0.0, -15.0],
        [0.0, 15.0],
        [0.0, 25.0],
        [3.0, 25.0],
        [3.0, -15.0],
    ];
    assert_eq!(over(&far, &[1, 2], 5.0), Some((2, true)));
}

/// Neither the walls nor the plane: the face goes on behind the walls farther out than they stand,
/// or by more of the blend's depth than they take. Not deep enough to go behind them, the walls end
/// the blend.
#[test]
fn where_neither_the_walls_nor_the_plane_end_it_is_not_known() {
    let flared = [
        [0.0, -15.0],
        [0.0, 15.0],
        [1.0, 15.0],
        [3.0, 18.0],
        [3.25, 25.0],
        [4.0, 25.0],
        [4.0, -15.0],
    ];
    let leaning_step = [
        [0.0, -15.0],
        [0.0, 15.0],
        [1.0, 15.0],
        [1.2, 30.0],
        [3.0, 30.0],
        [3.0, -15.0],
    ];
    assert_eq!(read(&sides_of(&flared), &[1, 2], 5.0), None);
    // the same, the wall's own back running level from the walls' ends to where the ceiling widens
    let ledge = [
        [0.0, -15.0],
        [0.0, 15.0],
        [1.0, 15.0],
        [3.0, 18.0],
        [3.0, 25.0],
        [4.0, 25.0],
        [4.0, -15.0],
    ];
    assert_eq!(read(&sides_of(&ledge), &[1, 2, 3], 5.0), None);
    assert_eq!(
        read(&sides_of(&ledge), &[1, 2, 3], 2.9),
        Some(Some((2, false)))
    );
    assert_eq!(
        read(&sides_of(&flared), &[1, 2], 2.9),
        Some(Some((2, true)))
    );
    assert_eq!(read(&sides_of(&leaning_step), &[1, 2], 5.0), None);
    assert_eq!(
        read(&sides_of(&leaning_step), &[1, 2], 1.1),
        Some(Some((2, true)))
    );
}

fn nurbs(degree: usize, points: &[[f64; 2]]) -> Curve {
    let knots = [vec![0.0; degree + 1], vec![1.0; degree + 1]].concat();
    let points = points.iter().map(|p| [p[0], p[1], 0.0]).collect();
    let knots = KnotVector::new(degree, knots).unwrap();
    Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into())
}

fn past(curve: &Curve, over: [f64; 2], back: f64) -> bool {
    let (o, x, y) = (Point3::ORIGIN, Vec3::X, Vec3::Y);
    let over = Extent1d::new(over[0], over[1]).unwrap();
    comes_past(curve, over, (o, y), (o, x), back, 1e-5)
}

/// t2's foot, `(1 + 2 t, 0.4 t - t^2)`: 0.04 past the plane at a fifth, under it at the middle and
/// the end. Past it whole and in its first part, not in the rest, nor where the band ends before.
#[test]
fn a_foot_past_the_plane_between_its_middle_and_its_ends_is_past() {
    let bow = nurbs(2, &[[1.0, 0.0], [2.0, 0.2], [3.0, -0.6]]);
    assert!(past(&bow, [0.0, 1.0], 5.0));
    assert!(past(&bow, [0.0, 0.25], 5.0));
    assert!(past(&bow, [0.25, 1.0], 5.0));
    assert!(!past(&bow, [0.41, 1.0], 5.0));
    assert!(!past(&bow, [0.0, 1.0], 1.0));
    // on the plane, and within the resolution of it, whatever keeps the curve
    let flat = nurbs(1, &[[0.0, 0.0], [3.0, 0.0]]);
    let line = Curve::Line(Line::through(Point3::ORIGIN, Point3::new(3.0, 0.0, 0.0)).unwrap());
    for c in [flat, line, nurbs(2, &[[0.0, 0.0], [1.5, 1e-6], [3.0, 0.0]])] {
        assert!(!past(&c, [0.0, 1.0], 5.0));
    }
}

/// One bar for a foot whole and in part: `(1 + t, 1.5 tol t)` is past the plane by more than `tol`
/// from two thirds on, where its middle whole is not; at `0.9 tol` it is past nowhere.
#[test]
fn a_foot_just_past_the_plane_is_past_whole_and_in_part() {
    for (most, want) in [(1.5e-5, true), (0.9e-5, false)] {
        let ends = [[1.0, 0.0], [2.0, most]];
        let half = [[1.5, 0.5 * most], [2.0, most]];
        for degree in [1, 3] {
            let kept = |[a, b]: [[f64; 2]; 2]| {
                let n = degree;
                let at = |i: usize, k: usize| {
                    let s = i as f64 / n as f64;
                    a[k] + (b[k] - a[k]) * s
                };
                let points: Vec<[f64; 2]> = (0..=n).map(|i| [at(i, 0), at(i, 1)]).collect();
                nurbs(n, &points)
            };
            assert_eq!(past(&kept(ends), [0.0, 1.0], 5.0), want);
            assert_eq!(past(&kept(ends), [0.5, 1.0], 5.0), want);
            assert_eq!(past(&kept(half), [0.0, 1.0], 5.0), want);
        }
    }
}

/// t2's foot over an interval no number divides, `[1, next_up(1)]`: its middle rounds to an end,
/// where it stands on the plane, and it is past the plane by 0.04 inside.
#[test]
fn a_foot_over_an_interval_that_does_not_divide_is_read_whole() {
    let (a, b) = (1.0, 1.0_f64.next_up());
    let knots = KnotVector::new(2, vec![a, a, a, b, b, b]).unwrap();
    let points = [[1.0, 0.0], [2.0, 0.2], [3.0, -0.6]];
    let points = points.iter().map(|p| [p[0], p[1], 0.0]).collect();
    let bow = Curve::Nurbs(NurbsCurve::new(knots, points, None).unwrap().into());
    assert!(past(&bow, [a, b], 5.0));
}

/// Rows `PF6353`, `PF6593` (D132): a column 10 x 10 beside a step 9 down, and a recess behind a
/// skin 1 thick, the edge's other end open. On the face the blend lies on both run alike, 1 deep,
/// on past the end, and back to a far wall, so [`bound`] says of both that walls bound the opening.
/// The edge's other face tells them apart: at the column it ends on the step's top, a wall's foot
/// there too, and beside the recess it goes on past the end.
#[test]
fn a_column_beside_a_step_is_told_from_a_recess_by_the_edge_s_other_face() {
    use scx_boolean::{BooleanOp, boolean};
    let doc = Document::default();
    let block = |lo: [f64; 3], hi: [f64; 3]| {
        let ring = [
            [lo[0], lo[1]],
            [hi[0], lo[1]],
            [hi[0], hi[1]],
            [lo[0], hi[1]],
        ];
        let region = Region::new(sides_of(&ring), Vec::new(), doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(lo[2]), Length::from_mm(hi[2]));
        let mut plain = PlainCx::new();
        let made = scx_make::extrude(&region, &Frame::WORLD, span, &mut plain.cx(&doc));
        made.unwrap().body
    };
    let op = |a: &Brep, b: &Brep, op| {
        let mut plain = PlainCx::new();
        boolean(a, b, op, &mut plain.cx(&doc)).unwrap().body
    };
    let step = op(
        &block([0.0; 3], [20.0; 3]),
        &block([-1.0, -1.0, 11.0], [21.0, 9.0, 21.0]),
        BooleanOp::Subtract,
    );
    let column = op(
        &step,
        &block([0.0, 0.0, 10.0], [10.0, 10.0, 30.0]),
        BooleanOp::Union,
    );
    let wall = block([0.0, -15.0, 0.0], [3.0, 30.0, 60.0]);
    let window = op(
        &wall,
        &block([-1.0, -16.0, 15.0], [4.0, 15.0, 45.0]),
        BooleanOp::Subtract,
    );
    let recess = op(
        &window,
        &block([1.0, 14.0, 15.0], [4.0, 20.0, 45.0]),
        BooleanOp::Subtract,
    );
    let near = |p: Point3, q: [f64; 3]| (p - Point3::new(q[0], q[1], q[2])).length() < 1e-9;
    // the pick's ends, the one on the wall first; a point of the face its blend lies on; how deep;
    // whether the other face ends on the wall's top
    for (what, body, [end, far], within, reach, shelf) in [
        (
            "column",
            &column,
            [[10.0, 10.0, 20.0], [10.0, 10.0, 30.0]],
            [10.0, 5.0, 25.0],
            10.1,
            true,
        ),
        (
            "recess",
            &recess,
            [[0.0, 15.0, 45.0], [0.0, -15.0, 45.0]],
            [2.0, 0.0, 45.0],
            5.0,
            false,
        ),
    ] {
        let pick = body
            .edges()
            .find(|e| {
                let [a, b] = e.ends().map(|v| body.vertex(v).unwrap().point());
                (near(a, end) && near(b, far)) || (near(a, far) && near(b, end))
            })
            .unwrap();
        let mut budget = scx_num::budget::Budget::unlimited();
        let stop = scx_num::budget::Stop::new();
        let at = Point3::new(within[0], within[1], within[2]);
        let face = pick
            .fins()
            .map(|f| f.face)
            .find(|&f| scx_bodyq::face_contains(body, f, at, &mut budget, &stop).unwrap())
            .unwrap();
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        let mut concave = |g: EdgeId| {
            crate::carry_on::concave_edge(body, g, reach, &mut budget, &cx).unwrap() == Some(true)
        };
        let foot = super::beside(body, face, pick.id())
            .unwrap()
            .into_iter()
            .find(|&g| {
                let ends = body.edge(g).unwrap().ends();
                ends.iter()
                    .any(|&v| near(body.vertex(v).unwrap().point(), end))
            })
            .unwrap();
        assert!(concave(foot), "{what}");
        let other = other_foot(body, face, [foot, pick.id()]).unwrap();
        assert_eq!(concave(other), shelf, "{what}");
        let is_foot = |e| Ok::<_, Infallible>(concave(e));
        let plane = plane_of(body, face);
        let run = bound(
            body,
            (face, &plane),
            [foot, pick.id()],
            reach,
            1e-5,
            is_foot,
        )
        .unwrap();
        assert!(matches!(run, Some(Bound::Across { .. })), "{what}: {run:?}");
    }
}
