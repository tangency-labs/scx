// Written for solidcorex. Apache-2.0.
//! Two rounds of one radius at a turn whose two edges share no wall, the walls above and below
//! them leaning by unlike angles: the rounds' axes pass apart, and their seam stands off the
//! mitre plane.
//!
//! The bar's section in `(y, z)` is the wedge at the origin between the walls through
//! `-LOW` and `-HIGH`, squared off behind. It runs along `x` from `-L` to 0, then on to `L`
//! moving by `-k` in `y` for each unit of `x`.
//!
//! **Truth.** At each height `z` the bar's outer wall stands at `Y(z)`, the first round at
//! `Y1(z)` and the second at `Y2(z) - k x`, and what lies past either round is taken: in all
//! `L (S1 + S2) + the integral of (Y1 - Y2)^2 / (2 k)`, `S1` and `S2` the areas the rounds take
//! from a section across `x`, closed forms. An end folded at `z = FOLD`, its lower face going back
//! by `b` for each unit down, takes `the integral of b (FOLD - z) (Y - Y1)` under the fold less;
//! one coming forward takes nothing more, the round stopping at the upper face's plane.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_curve::Curve;
use scx_num::cert::Basis;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

use crate::two_end_faces::{close, edge_at, polyhedron, sound, vol};

const L: f64 = 7.0;
/// How far the bar goes behind the edges.
const BACK: f64 = 5.0;
/// The wall under the edges and the one over them, as `y` and `z` from the edge.
const LOW: [f64; 2] = [0.9, -2.1];
const HIGH: [f64; 2] = [1.5, 1.7];
/// Where the near end is folded, between the first round's two feet.
const FOLD: f64 = -0.15;

/// The bar, its walls through `-low` and `-high` in `y`; its near end folded, the lower face
/// going back by `fold`, or flat.
fn bar(walls: [[f64; 2]; 2], k: f64, fold: Option<f64>) -> Brep {
    let (points, faces) = net(walls, k, fold);
    let faces: Vec<&[usize]> = faces.iter().map(Vec::as_slice).collect();
    polyhedron(&points, &faces)
}

/// [`bar`]'s corners, and its faces by them.
fn net([low, high]: [[f64; 2]; 2], k: f64, fold: Option<f64>) -> (Vec<Point3>, Vec<Vec<usize>>) {
    let section = [
        [0.0, 0.0],
        [-high[0], high[1]],
        [-BACK, high[1]],
        [-BACK, low[1]],
        [-low[0], low[1]],
    ];
    let mut points: Vec<Point3> = [(-L, 0.0), (0.0, 0.0), (L, -k * L)]
        .into_iter()
        .flat_map(|(x, by)| section.map(|[y, z]| Point3::new(x, y + by, z)))
        .collect();
    let n = section.len();
    let mut faces: Vec<Vec<usize>> = vec![(0..n).rev().collect(), (2 * n..3 * n).collect()];
    for part in [0, n] {
        for i in 0..n {
            let j = (i + 1) % n;
            faces.push([i, j, j + n, i + n].map(|q| q + part).to_vec());
        }
    }
    if let Some(by) = fold {
        let (on_low, on_back) = (points.len(), points.len() + 1);
        points.push(Point3::new(-L, -low[0] * FOLD / low[1], FOLD));
        points.push(Point3::new(-L, -BACK, FOLD));
        for i in [3, 4] {
            points[i] = Point3::new(-L + by * (FOLD - low[1]), points[i].y, low[1]);
        }
        faces[0] = vec![on_back, 2, 1, 0, on_low];
        faces.push(vec![4, 3, on_back, on_low]);
        // the fold's ends last: a face's plane is read at its first corner, theirs may be hollow
        for face in &mut faces {
            if face[..] == [2, 3, 3 + n, 2 + n] {
                *face = vec![3, 3 + n, 2 + n, 2, on_back];
            } else if face[..] == [4, 0, n, 4 + n] {
                *face = vec![0, n, 4 + n, 4, on_low];
            }
        }
    }
    (points, faces)
}

/// [`bar`] with a notch across the edge under the turn, `top` and `foot` the ends of its two
/// sides: on the edge, on the first wall and on the second.
fn notched(walls: [[f64; 2]; 2], k: f64, [top, foot]: [[Point3; 3]; 2]) -> Brep {
    let (mut points, mut faces) = net(walls, k, None);
    let at = points.len();
    points.extend(top);
    points.extend(foot);
    let [e0, a0, b0, e1, a1, b1] = [0, 1, 2, 3, 4, 5].map(|i| at + i);
    for face in &mut faces {
        if face[..] == [4, 0, 5, 9] {
            *face = vec![4, 0, 5, e0, a0, a1, e1, 9];
        } else if face[..] == [9, 5, 10, 14] {
            *face = vec![10, 14, 9, e1, b1, b0, e0, 5];
        }
    }
    faces.extend([vec![a0, e0, b0], vec![b1, e1, a1], vec![a1, a0, b0, b1]]);
    let faces: Vec<&[usize]> = faces.iter().map(Vec::as_slice).collect();
    polyhedron(&points, &faces)
}

/// The round in the section square to an edge whose walls stand at `scale` times their `y`: its
/// centre, and the area it takes.
fn rolled(walls: [[f64; 2]; 2], scale: f64, r: f64) -> ([f64; 2], f64) {
    let [t0, t1] = walls.map(|[y, z]| {
        let (y, long) = (-scale * y, fmath::hypot(scale * y, z));
        [y / long, z / long]
    });
    // half the wedge's angle: the walls' directions lie either side of the bisector by it
    let half = 0.5 * fmath::acos(t0[0] * t1[0] + t0[1] * t1[1]);
    let to = r / fmath::sin(half);
    let mid = [t0[0] + t1[0], t0[1] + t1[1]];
    let long = fmath::hypot(mid[0], mid[1]);
    let turn = core::f64::consts::FRAC_PI_2 - half;
    (
        mid.map(|c| c * to / long),
        r * r * (fmath::tan(turn) - turn),
    )
}

/// Where a round centred at `c` in the section square to its edge ([`rolled`]) stands at height
/// `z`, as `y` across the first edge: on its circle between its feet, else on the wall.
fn stands(walls: [[f64; 2]; 2], z: f64, c: [f64; 2], scale: f64, r: f64) -> f64 {
    let wall = if z < 0.0 { walls[0] } else { walls[1] };
    let y = -scale * wall[0] * z / wall[1];
    let long = fmath::hypot(scale * wall[0], wall[1]);
    // the foot of the centre on the wall
    let foot = (-scale * wall[0] * c[0] + wall[1] * c[1]) / long * wall[1] / long;
    let on = if z.abs() < foot.abs() {
        c[0] + (r * r - (z - c[1]) * (z - c[1])).max(0.0).sqrt()
    } else {
        y
    };
    on / scale
}

/// What the two rounds of `r` take, the near end's lower face going `back`.
fn taken(walls: [[f64; 2]; 2], k: f64, r: f64, back: f64) -> f64 {
    let along = fmath::hypot(k, 1.0);
    let [(c1, s1), (c2, s2)] = [1.0, 1.0 / along].map(|scale| rolled(walls, scale, r));
    let at = |z: f64, c: [f64; 2], scale: f64| stands(walls, z, c, scale, r);
    let n = 20_000;
    let step = 2.0 * r / f64::from(n);
    let apart: f64 = (0..n)
        .map(|i| {
            let z = (f64::from(i) + 0.5) * step - r;
            let gap = at(z, c1, 1.0) - at(z, c2, 1.0 / along);
            gap * gap
        })
        .sum();
    let under = (FOLD + r) / f64::from(n);
    let folded: f64 = (0..n)
        .map(|i| {
            let z = (f64::from(i) + 0.5) * under - r;
            let wall = -walls[0][0] * z / walls[0][1];
            back * (FOLD - z) * (wall - at(z, c1, 1.0))
        })
        .sum();
    L * (s1 + s2 * along) + apart * step / (2.0 * k) - folded * under
}

fn edges(body: &Brep, k: f64) -> Vec<EdgeId> {
    [
        Point3::new(-0.5 * L, 0.0, 0.0),
        Point3::new(0.5 * L, -0.5 * k * L, 0.0),
    ]
    .map(|q| edge_at(body, q))
    .to_vec()
}

fn round(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch) = (Settings::new(), Scratch::new());
    let stop = scx_num::budget::Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    blend(body, &[ask], &mut cx)
}

/// The rounds build and take what they should; whether their seam is a flat one.
fn builds(walls: [[f64; 2]; 2], k: f64, r: f64, back: Option<f64>) -> bool {
    let body = bar(walls, k, back);
    sound(&body);
    let made = round(&body, edges(&body, k), r)
        .unwrap_or_else(|e| panic!("{walls:?} {k} {r} {back:?}: {e} {e:?}"))
        .done
        .body;
    sound(&made);
    close(
        vol(&body) - vol(&made),
        taken(walls, k, r, back.unwrap_or(0.0).max(0.0)),
    );
    made.edges().any(|e| {
        matches!(e.shape(), scx_brep::EdgeShape::Curve { curve: Curve::Ellipse(c), .. }
            if c.frame().origin().x.abs() < r)
    })
}

/// Slight and wide turns, at radii whose axes pass from 1e-5 to 1e-2 apart (once refused as too
/// near straight to place the mitre, or as axes that do not meet).
#[test]
fn rounds_whose_axes_pass_apart_meet_in_their_own_section() {
    for (k, r) in [(0.03, 0.7), (0.05, 0.7), (0.05, 0.3), (0.3, 0.7)] {
        builds([LOW, HIGH], k, r, None);
    }
}

/// The two walls under the edges share the edge under the turn in two pieces, a notch between
/// them: the seam goes by the piece at the turn, whichever edge is picked first (once refused:
/// the walls were asked for the one edge they share).
#[test]
fn a_notch_down_the_edge_under_a_turn_leaves_the_seam() {
    const K: f64 = 0.3;
    let whole = bar([LOW, HIGH], K, None);
    let body = {
        let down = LOW[0] / LOW[1];
        // on the edge, a unit back on the first wall, and a unit on on the second
        let at = |z: f64| {
            [(0.0, 0.0), (-1.0, 0.0), (1.0, -K)].map(|(x, y)| Point3::new(x, y - down * z, z))
        };
        notched([LOW, HIGH], K, [at(-1.3), at(-1.7)])
    };
    sound(&body);
    let mut picked = edges(&body, K);
    for _ in 0..2 {
        let made = round(&body, picked.clone(), 0.7).unwrap().done.body;
        sound(&made);
        close(vol(&body) - vol(&made), taken([LOW, HIGH], K, 0.7, 0.0));
        assert_eq!(made.faces().len(), body.faces().len() + 2);
        picked.reverse();
    }
    assert!(vol(&body) < vol(&whole) - 0.01);
}

/// A lump stands in front of the second lower wall, its sides the first lower wall and the
/// second upper one: these meet along its ridge, away from the turn. The seam is the one the two
/// rounds have without it, whichever edge is picked first; the second ends on the lump's side.
#[test]
fn walls_that_meet_again_in_front_of_a_turn_leave_its_seam() {
    const K: f64 = 0.6;
    // where the lump's side meets the second edge, along `x`, and the edge under the turn, down
    let (on_edge, under) = (4.0, 1.5);
    let [low, high] = [LOW, HIGH].map(|[y, z]| -y / z);
    let p = Point3::new;
    let ridge = |z: f64| p((high - low) * z / K, low * z, z);
    let near = ridge(-1.0 / (ridge(-1.0).x / on_edge + 1.0 / under));
    let ([low_y, foot], [high_y, top]) = (LOW, HIGH);
    let points = [
        p(0.0, 0.0, 0.0),
        // the near end's section
        p(-L, 0.0, 0.0),
        p(-L, -high_y, top),
        p(-L, -BACK, top),
        p(-L, -BACK, foot),
        p(-L, -low_y, foot),
        // over and under the turn
        p(0.0, -high_y, top),
        p(0.0, -BACK, top),
        p(0.0, -BACK, foot),
        // the far end's
        p(L, -high_y - K * L, top),
        p(L, -BACK - K * L, top),
        p(L, -BACK - K * L, foot),
        p(L, high * foot - K * L, foot),
        // the lump's side and its ridge
        p(on_edge, -on_edge * K, 0.0),
        p(0.0, low * -under, -under),
        near,
        ridge(foot),
    ];
    let body = polyhedron(
        &points,
        &[
            &[5, 1, 0, 14, 15, 16],
            &[1, 2, 6, 0],
            &[6, 9, 12, 16, 15, 13, 0],
            &[14, 0, 13],
            &[14, 13, 15],
            &[1, 5, 4, 3, 2],
            &[9, 10, 11, 12],
            &[2, 3, 7, 6],
            &[6, 7, 10, 9],
            &[3, 4, 8, 7],
            &[7, 8, 11, 10],
            &[4, 5, 16, 12, 11, 8],
        ],
    );
    sound(&body);
    let along = 1.0 / fmath::hypot(K, 1.0);
    for r in [0.2, 0.7] {
        // the second round goes to the lump's side, not to `x = L`
        let (c, _) = rolled([LOW, HIGH], along, r);
        let n = 200_000;
        let step = 2.0 * r / f64::from(n);
        let short: f64 = (0..n)
            .map(|i| {
                let z = (f64::from(i) + 0.5) * step - r;
                let wall = if z < 0.0 { low * z } else { high * z };
                let off = wall - stands([LOW, HIGH], z, c, along, r);
                off * (L - on_edge * (1.0 + z / under))
            })
            .sum();
        let want = taken([LOW, HIGH], K, r, 0.0) - short * step;
        let mut picked = vec![
            edge_at(&body, p(-0.5 * L, 0.0, 0.0)),
            edge_at(&body, p(0.5 * on_edge, -0.5 * on_edge * K, 0.0)),
        ];
        for _ in 0..2 {
            let made = round(&body, picked.clone(), r).unwrap().done.body;
            sound(&made);
            close(vol(&body) - vol(&made), want);
            picked.reverse();
        }
    }
}

/// The seam is a fitted curve, and its edge says how far it may stand off the rounds.
#[test]
fn the_seam_records_its_bound() {
    let body = bar([LOW, HIGH], 0.3, None);
    let made = round(&body, edges(&body, 0.3), 0.7).unwrap().done.body;
    let mut seams = 0;
    for e in made.edges() {
        if let scx_brep::EdgeShape::Curve { curve, .. } = e.shape()
            && matches!(curve, Curve::Nurbs(_))
        {
            seams += 1;
            let rec = e.accuracy().expect("a bound");
            assert!(matches!(rec.basis, Basis::Certified(_)), "{rec:?}");
            let acc = rec.acc.length().mm();
            assert!(acc > 0.0 && acc <= made.resolution().approx().mm(), "{acc}");
        }
    }
    assert_eq!(seams, 1);
}

/// The limit: turns so slight that the axes pass within twice the tolerance of each other are
/// refused by name. Built, the seam of the first two had a bend the full check finds.
#[test]
fn a_turn_too_slight_to_place_the_seam_is_refused() {
    for (k, r) in [(0.004, 0.7), (0.008, 0.7), (0.012, 0.7)] {
        let body = bar([LOW, HIGH], k, None);
        let e = round(&body, edges(&body, k), r).unwrap_err();
        assert_eq!(e.name(), "blend_near_straight", "{k}: {e}");
    }
}

/// The limit: walls that lean alike, whose rounds' axes meet and whose seam is the mitre's flat
/// one.
#[test]
fn rounds_between_walls_that_lean_alike_meet_in_a_flat_seam() {
    let up = [LOW[0], -LOW[1]];
    for (k, r) in [(0.05, 0.7), (0.3, 0.7)] {
        assert!(builds([LOW, up], k, r, None), "{k}");
    }
}

/// The rounds end on a wall folded within their depth, cut there by each of its faces in turn
/// (once refused: the turn's four edges kept the end from the trim that cuts a lone round), or
/// by the upper one's plane where the lower one comes forward.
#[test]
fn rounds_that_turn_end_on_a_folded_wall() {
    let up = [LOW[0], -LOW[1]];
    for walls in [[LOW, HIGH], [LOW, up]] {
        for back in [0.6, -0.3] {
            builds(walls, 0.05, 0.7, Some(back));
        }
    }
}
