// Written for solidcorex. Apache-2.0.
//! Two sheets turned about one axis, written from their profiles: the poles `(r, z)` of a spline that
//! starts on the circle of radius 10 at height 0. Both leave it along one line, one inwards and the other
//! outwards. Where else two such sheets meet is where their profiles do, which is read from the profiles alone.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::FRAC_1_SQRT_2;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Document, Draft, EdgeGeom, EdgeUse, FaceRecord, LoopRecord, RegionId, ShellRecord, VertexId,
    VertexRecord,
};
use scx_curve::{Curve, Line2};
use scx_num::cert::Proofs;
use scx_num::vector2d::Vec2;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::Net;
use scx_surface::Surface;

use super::*;
use crate::Findings;

const LIMITS: (f64, f64) = (1e-5, 1e-6);
const RADIUS: f64 = 10.0;
/// The direction both profiles leave the circle along: a sine of 0.447 to the cylinder.
const WAY: [f64; 2] = [0.447_213_595_499_957_9, -0.894_427_190_999_915_9];

/// How a pair is written.
#[derive(Clone, Copy, Debug)]
struct How {
    /// The quarters of a turn the inner sheet and the outer one take.
    quarters: [usize; 2],
    outer_first: bool,
    /// The inner sheet's profile runs towards the circle, not from it.
    back: bool,
    /// Where the axis points: not along one of the three directions where set.
    leans: bool,
    /// A pole of the outer sheet away from the circle moved towards the axis, and half as much again up.
    dent: f64,
}

const PLAIN: How = How {
    quarters: [4, 4],
    outer_first: false,
    back: true,
    leans: false,
    dent: 0.0,
};

/// Uniform knots for `n` poles, from 0 to 1, the ends full.
fn knots(degree: usize, n: usize) -> Vec<f64> {
    let inner = n - degree;
    let mut out = vec![0.0; degree];
    out.extend((0..=inner).map(|i| i as f64 / inner as f64));
    out.extend(vec![1.0; degree]);
    out
}

fn along(at: [f64; 2], by: f64) -> [f64; 2] {
    [at[0] + by * WAY[0], at[1] + by * WAY[1]]
}

/// The pole `k` of a turn in quarters, as two coordinates square to the axis and a weight.
fn round(k: usize) -> ([f64; 2], f64) {
    const ROUND: [[f64; 2]; 8] = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
    ];
    (
        ROUND[k % 8],
        if k.is_multiple_of(2) {
            1.0
        } else {
            FRAC_1_SQRT_2
        },
    )
}

fn place(how: How, [x, y, z]: [f64; 3]) -> [f64; 3] {
    if !how.leans {
        return [x, y, z];
    }
    // three directions square to each other, and a place away from the origin
    let d = [[0.6, 0.64, 0.48], [-0.8, 0.48, 0.36], [0.0, -0.6, 0.8]];
    let at = [3.0, -7.0, 11.0];
    [0, 1, 2].map(|k| at[k] + x * d[0][k] + y * d[1][k] + z * d[2][k])
}

/// Knots of a turn through `quarters`, a quarter for each unit.
fn turn(quarters: usize) -> Vec<f64> {
    let mut out = vec![0.0];
    for q in 0..=quarters {
        out.extend([q as f64; 2]);
    }
    out.push(quarters as f64);
    out
}

/// A row of a turn's poles at the radius and height `at`.
fn row(how: How, quarters: [usize; 2], [r, z]: [f64; 2]) -> (Vec<[f64; 3]>, Vec<f64>) {
    (2 * quarters[0]..=2 * quarters[1])
        .map(|k| {
            let (c, w) = round(k);
            (place(how, [r * c[0], r * c[1], z]), w)
        })
        .unzip()
}

fn arc(how: How, quarters: [usize; 2], at: [f64; 2]) -> Curve {
    let (points, weights) = row(how, quarters, at);
    let knots = turn(quarters[1] - quarters[0]);
    let knots = knots.iter().map(|k| k + quarters[0] as f64).collect();
    let knots = KnotVector::new(2, knots).unwrap();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(knots, points, Some(weights)).unwrap(),
    ))
}

struct Sheet {
    poles: Vec<[f64; 2]>,
    quarters: usize,
    /// The quarters of its turn at the circle's end that are the shared edge.
    joined: usize,
    /// Whether the profile starts on the circle.
    from: bool,
    dent: f64,
}

fn vertex(d: &mut Draft, p: Point3) -> VertexId {
    d.add_vertex(VertexRecord::new(p)).unwrap()
}

/// The two sheets as one body: the profiles' poles of the inner one and the outer one, each from the circle.
fn body(inner: &[[f64; 2]], outer: &[[f64; 2]], how: How) -> Brep {
    let [qi, qo] = how.quarters;
    let joined = qi.min(qo);
    let mut inner_poles = inner.to_vec();
    if how.back {
        inner_poles.reverse();
    }
    let mut sheets = vec![
        Sheet {
            poles: inner_poles,
            quarters: qi,
            joined,
            from: !how.back,
            dent: 0.0,
        },
        Sheet {
            poles: outer.to_vec(),
            quarters: qo,
            joined,
            from: true,
            dent: how.dent,
        },
    ];
    if how.outer_first {
        sheets.reverse();
    }
    let doc = Document::default();
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let interval = |a: usize, b: usize| Extent1d::new(a as f64, b as f64).unwrap();
    // the shared arc, as the outer sheet has it
    let circle = arc(how, [0, joined], [RADIUS, 0.0]);
    let start = vertex(&mut d, circle.point(0.0));
    let end = if joined == 4 {
        start
    } else {
        vertex(&mut d, circle.point(joined as f64))
    };
    let shape = EdgeShape::Curve {
        curve: circle,
        interval: interval(0, joined),
    };
    let shared = d.add_edge(EdgeGeom::new(shape, [start, end])).unwrap();
    for s in sheets {
        let n = s.poles.len();
        let degree = (n - 1).min(3);
        let profile = knots(degree, n);
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for k in 0..=2 * s.quarters {
            let (c, w) = round(k);
            for (j, &[r, z]) in s.poles.iter().enumerate() {
                // the next pole but one from the far rim, so the sheet leaves the circle as it did
                let dent = if k == 1 && j + 2 == n { s.dent } else { 0.0 };
                let (r, z) = (r - dent, z + 1.5 * dent);
                points.push(place(how, [r * c[0], r * c[1], z]));
                weights.push(w);
            }
        }
        let rows = 2 * s.quarters + 1;
        let surface = NurbsSurface::new(
            KnotVector::new(2, turn(s.quarters)).unwrap(),
            KnotVector::new(degree, profile.clone()).unwrap(),
            Net::new(rows, n, points).unwrap(),
            Some(Net::new(rows, n, weights).unwrap()),
        )
        .unwrap();
        // the profile at the start of the turn and at its end
        let side = |q: usize| {
            let (c, _) = round(2 * q);
            let poles = s
                .poles
                .iter()
                .map(|&[r, z]| place(how, [r * c[0], r * c[1], z]))
                .collect();
            let knots = KnotVector::new(degree, profile.clone()).unwrap();
            Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap()))
        };
        let far = if s.from { s.poles[n - 1] } else { s.poles[0] };
        let whole = s.quarters == 4;
        let (near_v, far_v) = if s.from { (0.0, 1.0) } else { (1.0, 0.0) };
        let far_arc = arc(how, [0, s.quarters], far);
        let far_start = vertex(&mut d, far_arc.point(0.0));
        let far_end = if whole {
            far_start
        } else {
            vertex(&mut d, far_arc.point(s.quarters as f64))
        };
        let mut edge = |curve: Curve, over: Extent1d, ends: [VertexId; 2]| {
            let shape = EdgeShape::Curve {
                curve,
                interval: over,
            };
            d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
        };
        let far_edge = edge(far_arc, interval(0, s.quarters), [far_start, far_end]);
        let ends = |near: VertexId, far: VertexId| if s.from { [near, far] } else { [far, near] };
        let first = edge(side(0), interval(0, 1), ends(start, far_start));
        // past the shared arc the sheet's own rim goes on
        let mut rim = vec![(shared, [0, s.joined])];
        let mut near_end = end;
        if s.joined < s.quarters {
            let on = arc(how, [s.joined, s.quarters], [RADIUS, 0.0]);
            near_end = if whole {
                start
            } else {
                vertex(&mut d, on.point(s.quarters as f64))
            };
            let shape = EdgeShape::Curve {
                curve: on,
                interval: interval(s.joined, s.quarters),
            };
            let on = d.add_edge(EdgeGeom::new(shape, [end, near_end])).unwrap();
            rim.push((on, [s.joined, s.quarters]));
        }
        let last = if whole {
            first
        } else {
            let shape = EdgeShape::Curve {
                curve: side(s.quarters),
                interval: interval(0, 1),
            };
            d.add_edge(EdgeGeom::new(shape, ends(near_end, far_end)))
                .unwrap()
        };
        let across = |v: f64, [a, b]: [usize; 2]| UseGeom::Pcurve {
            curve: Curve2::Line(Line2::new(Point2::new(0.0, v), Vec2::new(1.0, 0.0)).unwrap()),
            interval: interval(a, b),
        };
        let up = |u: f64| UseGeom::Pcurve {
            curve: Curve2::Line(Line2::new(Point2::new(u, 0.0), Vec2::new(0.0, 1.0)).unwrap()),
            interval: interval(0, 1),
        };
        // round the box of the parameters, its inside to the left
        let far_use = (far_edge, across(far_v, [0, s.quarters]));
        let near_uses = rim.iter().map(|&(e, over)| (e, across(near_v, over)));
        let (bottom, top): (Vec<_>, Vec<_>) = if s.from {
            (near_uses.collect(), vec![far_use])
        } else {
            (vec![far_use], near_uses.collect())
        };
        let mut uses = Vec::new();
        let forward = |(e, g)| EdgeUse::new(e, Sense::Forward, g);
        let reversed = |(e, g)| EdgeUse::new(e, Sense::Reversed, g);
        uses.extend(bottom.into_iter().map(forward));
        uses.push(forward((last, up(s.quarters as f64))));
        uses.extend(top.into_iter().rev().map(reversed));
        uses.push(reversed((first, up(0.0))));
        d.add_face(FaceRecord::new(
            Surface::Nurbs(Arc::new(surface)),
            [shell, shell],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

fn ask(b: &Brep, swapped: bool, budget: &mut Budget, stop: &Stop) -> Result<bool, Halt> {
    let mut faces: Vec<Face<'_>> = b.faces().collect();
    if swapped {
        faces.reverse();
    }
    let faces = [faces[0], faces[1]];
    let nets = faces.map(|f| match f.surface() {
        Surface::Nurbs(n) => (&**n, 0.0),
        other => panic!("{other:?}"),
    });
    let shared: Vec<EdgeId> = (b.edges())
        .filter(|e| {
            let on = |f: Face<'_>| e.uses().any(|u| u.face().id() == f.id());
            on(faces[0]) && on(faces[1])
        })
        .map(Edge::id)
        .collect();
    assert_eq!(shared.len(), 1);
    let mut kept = Kept::default();
    either_side(b, faces, nets, &shared, LIMITS, &mut kept, budget, stop)
}

fn proved(b: &Brep) -> bool {
    let [one, two] =
        [false, true].map(|s| ask(b, s, &mut Budget::unlimited(), &Stop::new()).unwrap());
    assert_eq!(one, two, "by the order of the faces");
    one
}

fn found(b: &Brep, proofs: Proofs) -> Findings {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    crate::faces_cross(b, &mut cx).unwrap()
}

/// The inner sheet: in along the line and then up.
fn inner() -> Vec<[f64; 2]> {
    let on = [RADIUS, 0.0];
    vec![on, along(on, -2.0), [6.0, 3.0]]
}

/// The outer one: out along the line and then down.
fn outer() -> Vec<[f64; 2]> {
    let on = [RADIUS, 0.0];
    vec![on, along(on, 2.0), [12.5, -5.0]]
}

/// An outer sheet that turns back over the circle and comes down through the inner one's line `by`
/// inside the circle: no farther from the circle anywhere on that way than some times `by`.
fn turned_back(by: f64) -> Vec<[f64; 2]> {
    let on = [RADIUS, 0.0];
    let square = [-WAY[1], WAY[0]];
    let beside = |p: [f64; 2], h: f64| [p[0] + h * square[0], p[1] + h * square[1]];
    vec![
        on,
        along(on, by),
        beside(along(on, by), 2.0 * by),
        beside(along(on, -by), 2.0 * by),
        beside(along(on, -by), -2.0 * by),
    ]
}

/// De Boor's rule on a clamped uniform spline.
fn at(poles: &[[f64; 2]], t: f64) -> [f64; 2] {
    let p = (poles.len() - 1).min(3);
    let k = knots(p, poles.len());
    let s = (p..poles.len() - 1).find(|&i| t < k[i + 1]);
    let s = s.unwrap_or(poles.len() - 1);
    let mut d: Vec<[f64; 2]> = (0..=p).map(|j| poles[j + s - p]).collect();
    for r in 1..=p {
        for j in (r..=p).rev() {
            let (a, b) = (k[j + s - p], k[j + 1 + s - r]);
            let f = (t - a) / (b - a);
            d[j] = [0, 1].map(|i| (1.0 - f) * d[j - 1][i] + f * d[j][i]);
        }
    }
    d[p]
}

/// How far from the circle the farthest place is where the two profiles cross, as their chords tell.
fn farthest(one: &[[f64; 2]], two: &[[f64; 2]]) -> f64 {
    const CHORDS: usize = 400;
    let line = |p: &[[f64; 2]]| -> Vec<[f64; 2]> {
        // closer together near the circle, where the smallest of them are
        (0..=CHORDS)
            .map(|k| at(p, scx_num::fmath::powi(k as f64 / CHORDS as f64, 3)))
            .collect()
    };
    let (one, two) = (line(one), line(two));
    let cross = |a: [f64; 2], b: [f64; 2]| a[0] * b[1] - a[1] * b[0];
    let less = |a: [f64; 2], b: [f64; 2]| [a[0] - b[0], a[1] - b[1]];
    let mut most = 0.0_f64;
    for a in one.windows(2) {
        for b in two.windows(2) {
            let (u, v, w) = (less(a[1], a[0]), less(b[1], b[0]), less(b[0], a[0]));
            let by = cross(u, v);
            if by == 0.0 {
                continue;
            }
            let (s, t) = (cross(w, v) / by, cross(w, u) / by);
            if (0.0..=1.0).contains(&s) && (0.0..=1.0).contains(&t) {
                let p = [a[0][0] + s * u[0], a[0][1] + s * u[1]];
                most = most.max(scx_num::fmath::hypot(p[0] - RADIUS, p[1]));
            }
        }
    }
    most
}

/// A round inside the cylinder and a side outside it: proved, whole turns and parts of one, either face first, the
/// inner net written either way and the axis in any direction.
#[test]
fn sheets_to_either_side_are_proved() {
    for quarters in [[4, 4], [2, 2], [1, 1]] {
        for outer_first in [false, true] {
            for back in [false, true] {
                for leans in [false, true] {
                    let how = How {
                        quarters,
                        outer_first,
                        back,
                        leans,
                        ..PLAIN
                    };
                    let b = body(&inner(), &outer(), how);
                    assert!(proved(&b), "{how:?}");
                    for proofs in [Proofs::Sample, Proofs::Prove] {
                        assert!(found(&b, proofs).is_clean(), "{how:?} {proofs:?}");
                    }
                }
            }
        }
    }
}

/// An outer sheet that comes back through the inner one, from twice the allowance off the circle to some millimetres:
/// never proved, and the check doesn't call the pair clean.
#[test]
fn a_sheet_that_comes_back_is_not_proved() {
    for by in [2.3e-5, 5e-5, 1e-3, 0.1, 1.0] {
        let two = turned_back(by);
        let gone = farthest(&inner(), &two);
        assert!(gone > 2e-5, "{by}: they cross {gone} off the circle");
        for outer_first in [false, true] {
            for leans in [false, true] {
                let how = How {
                    outer_first,
                    leans,
                    ..PLAIN
                };
                let b = body(&inner(), &two, how);
                assert!(!proved(&b), "{by} {how:?}");
                // nearer than that the search takes half a minute, and leaves the pair undecided
                if by >= 0.1 && !leans {
                    for proofs in [Proofs::Sample, Proofs::Prove] {
                        assert!(!found(&b, proofs).is_clean(), "{by} {how:?} {proofs:?}");
                    }
                }
            }
        }
    }
}

/// The inner sheet goes on up, out over the cylinder and through the other, which stands there: a second
/// circle, far from the one they share, and one that the two only touch on.
#[test]
fn a_second_circle_is_not_proved() {
    let on = [RADIUS, 0.0];
    let over = vec![on, along(on, -3.0), [5.0, 8.0], [9.0, 12.0], [16.0, 9.0]];
    let stands = vec![on, along(on, 2.0), [14.0, 0.0], [14.0, 6.0], [12.0, 14.0]];
    assert!(farthest(&over, &stands) > 5.0);
    // the same line in a second place: both profiles have the straight of these three poles in them
    let touch = |r: f64| {
        let side = if r > 0.0 { 1.0 } else { -1.0 };
        vec![
            on,
            along(on, side * 2.0),
            [RADIUS + side * 5.0, 4.0],
            [RADIUS, 8.0 - side * 3.0],
            [RADIUS, 8.0],
        ]
    };
    for (name, one, two) in [
        ("through", over, stands),
        ("touching", touch(-1.0), touch(1.0)),
    ] {
        let b = body(&one, &two, PLAIN);
        assert!(!proved(&b), "{name}");
        for proofs in [Proofs::Sample, Proofs::Prove] {
            assert!(!found(&b, proofs).is_clean(), "{name} {proofs:?}");
        }
    }
}

/// A dent in the outer sheet at one place of the turn, deep enough to reach through the inner one.
#[test]
fn a_dent_through_the_inner_sheet_is_not_proved() {
    let on = [RADIUS, 0.0];
    let outer = [
        on,
        along(on, 1.0),
        along(on, 2.0),
        [12.0, -4.0],
        [12.5, -6.0],
    ];
    assert!(proved(&body(&inner(), &outer, PLAIN)));
    for dent in [20.0, 30.0] {
        for leans in [false, true] {
            let how = How {
                leans,
                dent,
                ..PLAIN
            };
            let b = body(&inner(), &outer, how);
            assert!(!proved(&b), "{how:?}");
            assert!(!found(&b, Proofs::Sample).list.is_empty(), "{how:?}");
        }
    }
}

/// Past the end of the shared arc the outer sheet's own rim bounds it: the way out may end there, so nothing is proved.
#[test]
fn a_rim_that_goes_on_past_the_shared_arc_is_not_proved() {
    for quarters in [[1, 2], [2, 3], [1, 4]] {
        for leans in [false, true] {
            let how = How {
                quarters,
                leans,
                ..PLAIN
            };
            let outside_only = ask_on_outer(&body(&inner(), &outer(), how));
            assert!(!outside_only, "{how:?}");
        }
    }
}

/// The proof with the way out on the outer sheet alone.
fn ask_on_outer(b: &Brep) -> bool {
    let faces: Vec<Face<'_>> = b.faces().collect();
    let side = |k: usize| {
        let Surface::Nurbs(net) = faces[k].surface() else {
            panic!("a net");
        };
        Side {
            face: faces[k],
            net,
            pad: 0.0,
            climbs: k == 0,
        }
    };
    let both = |e: &Edge<'_>| {
        let on = |k: usize| e.uses().any(|u| u.face().id() == faces[k].id());
        on(0) && on(1)
    };
    let shared = b.edges().find(both).unwrap();
    let (line, _) = circle(shared.shape(), LIMITS.0).unwrap();
    let (mut kept, mut free, stop) = (Kept::default(), Budget::unlimited(), Stop::new());
    let line = kept.line(line, LIMITS.1, &mut free, &stop).unwrap();
    let (on, other) = (side(1), side(0));
    apart(
        on,
        other,
        line,
        &[shared.id()],
        LIMITS,
        &mut kept,
        &mut free,
        &stop,
    )
    .unwrap()
}

/// Profiles by chance, at sizes from five times the allowance to the sheets' own: whenever the pair is proved, the
/// profiles do not cross farther from the circle than the allowance. Many of each kind are among them.
#[test]
fn no_pair_that_crosses_is_proved() {
    let mut state = 0x2875_u64;
    let mut chance = move || {
        // the 64-bit generator of Steele, Lea and Flood
        state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let z = (state ^ (state >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        let z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        ((z ^ (z >> 31)) >> 11) as f64 / (1_u64 << 53) as f64
    };
    let on = [RADIUS, 0.0];
    for size in [5e-5, 1e-3, 0.1, 1.0] {
        let (mut told, mut crossing) = (0, 0);
        for _ in 0..400 {
            let mut profile = |side: f64| {
                let mut p = vec![on, along(on, side * size * (0.2 + chance()))];
                for _ in 0..3 {
                    let r = RADIUS + size * (side * 1.5 + 4.0 * (chance() - 0.5));
                    p.push([r, 6.0 * size * (chance() - 0.5)]);
                }
                p
            };
            let (one, two) = (profile(-1.0), profile(1.0));
            let gone = farthest(&one, &two);
            let b = body(&one, &two, PLAIN);
            let holds = proved(&b);
            told += usize::from(holds);
            crossing += usize::from(gone > LIMITS.0);
            assert!(!holds || gone <= LIMITS.0, "{gone} {one:?} {two:?}");
        }
        assert!(told > 5 && crossing > 5, "{size}: {told} {crossing}");
    }
}

/// The line the proof reads needn't be the axis: one a little off still serves, one farther off proves nothing, and neither
/// proves a pair that crosses.
#[test]
fn a_line_off_the_axis_proves_nothing_wrong() {
    let apart_by = |b: &Brep, off: f64| {
        let faces: Vec<Face<'_>> = b.faces().collect();
        let sides = [0, 1].map(|k| {
            let Surface::Nurbs(net) = faces[k].surface() else {
                panic!("a net");
            };
            Side {
                face: faces[k],
                net,
                pad: 0.0,
                climbs: k == 0,
            }
        });
        let on = |e: &Edge<'_>, k: usize| e.uses().any(|u| u.face().id() == faces[k].id());
        let shared = b.edges().find(|e| on(e, 0) && on(e, 1)).unwrap();
        let (mut line, _) = circle(shared.shape(), LIMITS.0).unwrap();
        line.at += line.across[0] * off;
        let (mut kept, mut free, stop) = (Kept::default(), Budget::unlimited(), Stop::new());
        let line = kept.line(line, LIMITS.1, &mut free, &stop).unwrap();
        [(0, 1), (1, 0)].map(|(i, j)| {
            let ids = [shared.id()];
            apart(
                sides[i], sides[j], line, &ids, LIMITS, &mut kept, &mut free, &stop,
            )
            .unwrap()
        })
    };
    let good = body(&inner(), &outer(), PLAIN);
    for off in [0.0, 1e-7] {
        assert_eq!(apart_by(&good, off), [true; 2], "{off}");
    }
    assert_eq!(apart_by(&good, 1e-3), [false; 2]);
    for by in [2e-5, 1e-3, 1.0] {
        let bad = body(&inner(), &turned_back(by), PLAIN);
        for off in [1e-6, 1e-3] {
            assert_eq!(apart_by(&bad, off), [false; 2], "{by} {off}");
        }
    }
}

/// A bore's wall runs on beside the cylinder: both faces are left to the other proofs before a net is read.
#[test]
fn a_wall_beside_the_cylinder_costs_a_look() {
    let on = [RADIUS, 0.0];
    let wall = vec![on, [RADIUS, 3.0], [RADIUS, 8.0]];
    let round = vec![on, [RADIUS, -1.0], [RADIUS + 1.0, -2.0]];
    let b = body(&wall, &round, PLAIN);
    let mut free = Budget::unlimited();
    assert!(!ask(&b, false, &mut free, &Stop::new()).unwrap());
    assert!(free.used() <= 2, "{}", free.used());
}

/// The work it takes is enough for it and one unit less is not; a stop ends it as a stop.
#[test]
fn a_short_budget_and_a_stop_come_out_as_themselves() {
    let b = body(&inner(), &outer(), PLAIN);
    let mut free = Budget::unlimited();
    assert!(ask(&b, false, &mut free, &Stop::new()).unwrap());
    let work = free.used();
    assert!(ask(&b, false, &mut Budget::new(work), &Stop::new()).unwrap());
    for short in 0..work {
        let got = ask(&b, false, &mut Budget::new(short), &Stop::new());
        assert!(matches!(got, Err(Halt::Exhausted)), "{short}");
    }
    let stop = Stop::new();
    stop.set();
    let got = ask(&b, false, &mut Budget::unlimited(), &stop);
    assert!(matches!(got, Err(Halt::Cancelled)));
}
