// Written for solidcorex. Apache-2.0.
//! Shells to the outside where a wall runs smoothly into the opened face (#3424).

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_1_SQRT_2, PI, SQRT_2};
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

use scx_brep::op::{Cx, Done, Event, NoTrace, Proofs, Scratch, Settings, Trace};
use scx_brep::{Brep, Document, EdgeShape, Entity, Origin, Touch};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Ellipse};
use scx_make::Turn;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath::{atan2, cos, sin};
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, Shelled, shell};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use crate::sc_b11::{
    block, cylinder, extrude_xy, face_at, fillet, frame, mm, p2, sphere, union, vol, with_cx,
};

type P = [f64; 2];

/// A side of an outline that runs round against the clock: a line, or an arc about `c`.
#[derive(Clone, Copy, Debug)]
struct Side {
    a: P,
    b: P,
    c: Option<P>,
}

fn sub(a: P, b: P) -> P {
    [a[0] - b[0], a[1] - b[1]]
}
fn dot(a: P, b: P) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}
fn cross(a: P, b: P) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}
fn len(a: P) -> f64 {
    dot(a, a).sqrt()
}
fn go(a: P, d: P, s: f64) -> P {
    [a[0] + s * d[0], a[1] + s * d[1]]
}
fn unit(a: P) -> P {
    [a[0] / len(a), a[1] / len(a)]
}

impl Side {
    /// An arc turning to the left (round on the outside).
    fn left(&self) -> bool {
        self.c
            .is_some_and(|c| cross(sub(self.a, c), sub(self.b, c)) > 0.0)
    }
    /// The way out of the material at the side's start and end.
    fn out(&self) -> [P; 2] {
        match self.c {
            None => {
                let d = unit(sub(self.b, self.a));
                [[d[1], -d[0]]; 2]
            }
            Some(c) => [self.a, self.b].map(|p| {
                let n = unit(sub(p, c));
                if self.left() { n } else { [-n[0], -n[1]] }
            }),
        }
    }
    fn turn(&self) -> f64 {
        let c = self.c.unwrap();
        let (u, v) = (sub(self.a, c), sub(self.b, c));
        atan2(cross(u, v), dot(u, v)).abs()
    }
    fn middle(&self) -> P {
        let m = [0.5 * (self.a[0] + self.b[0]), 0.5 * (self.a[1] + self.b[1])];
        match self.c {
            None => m,
            Some(c) => go(c, unit(sub(m, c)), len(sub(self.a, c))),
        }
    }
    /// Area and first moment about x = 0 of the strip `t` wide outside the side.
    fn strip(&self, t: f64) -> [f64; 2] {
        match self.c {
            None => {
                let area = len(sub(self.b, self.a)) * t;
                [area, area * (self.middle()[0] + 0.5 * t * self.out()[0][0])]
            }
            Some(c) => {
                let r = len(sub(self.a, c));
                let [p, q] = if self.left() { [r, r + t] } else { [r - t, r] };
                let w = self.turn();
                let area = 0.5 * w * (q * q - p * p);
                let mid = unit(sub(self.middle(), c))[0];
                let m = 2.0 * sin(0.5 * w) * mid * (q * q * q - p * p * p) / 3.0;
                [area, c[0] * area + m]
            }
        }
    }
}

/// The polygon `v`, each corner (x, y, r) rounded by r: side 2i is the line from corner i to i + 1, side 2i + 1 the
/// round of corner i + 1 (none where r is 0).
fn outline(v: &[[f64; 3]]) -> Vec<Option<Side>> {
    let n = v.len();
    let ends: Vec<_> = (0..n)
        .map(|i| {
            let (p, a, b) = (v[i], v[(i + n - 1) % n], v[(i + 1) % n]);
            let at = [p[0], p[1]];
            let (u, w) = (unit(sub([a[0], a[1]], at)), unit(sub([b[0], b[1]], at)));
            // half the corner's angle
            let half = 0.5 * atan2(cross(u, w).abs(), dot(u, w));
            let back = p[2] * cos(half) / sin(half);
            let mid = unit([u[0] + w[0], u[1] + w[1]]);
            (
                go(at, u, back),
                go(at, w, back),
                go(at, mid, p[2] / sin(half)),
            )
        })
        .collect();
    (0..n)
        .flat_map(|i| {
            let k = (i + 1) % n;
            let line = Side {
                a: ends[i].1,
                b: ends[k].0,
                c: None,
            };
            let arc = Side {
                a: ends[k].0,
                b: ends[k].1,
                c: Some(ends[k].2),
            };
            [
                (len(sub(line.a, line.b)) > 1e-9).then_some(line),
                (v[k][2] > 0.0).then_some(arc),
            ]
        })
        .collect()
}

fn segments(sides: &[Option<Side>]) -> Vec<Segment> {
    sides
        .iter()
        .flatten()
        .map(|s| {
            let (a, b) = (p2(s.a[0], s.a[1]), p2(s.b[0], s.b[1]));
            match s.c {
                None => Segment::line(a, b),
                Some(c) => {
                    let way = if s.left() {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    Segment::arc(p2(c[0], c[1]), a, b, way)
                }
            }
        })
        .collect()
}

/// Area and first moment of the walls `t` thick outside every side but those of `open`; at a line on the axis no wall.
fn walls(sides: &[Option<Side>], open: &[usize], t: f64, axis: bool) -> [f64; 2] {
    let kept: Vec<_> = sides
        .iter()
        .enumerate()
        .filter_map(|(i, s)| s.map(|s| (i, s)))
        .collect();
    let n = kept.len();
    let on = |s: &Side| axis && s.a[0].abs() < 1e-9 && s.b[0].abs() < 1e-9;
    let mut sum = [0.0; 2];
    for i in 0..n {
        let ((k, s), (l, next)) = (kept[i], kept[(i + 1) % n]);
        if open.contains(&k) || on(&s) {
            continue;
        }
        let [a, m] = s.strip(t);
        sum = [sum[0] + a, sum[1] + m];
        if open.contains(&l) || on(&next) {
            continue;
        }
        // the kite at a sharp corner
        let (u, w) = (s.out()[1], next.out()[0]);
        if cross(u, w) > 1e-9 {
            let k = t / (1.0 + dot(u, w));
            let tip = [k * (u[0] + w[0]), k * (u[1] + w[1])];
            let area = cross([t * u[0], t * u[1]], tip);
            // two mirrored triangles: their middles' mean
            let mean = (t * u[0] + tip[0]) / 3.0 + (t * w[0] + tip[0]) / 3.0;
            sum = [sum[0] + area, sum[1] + area * (s.b[0] + 0.5 * mean)];
        }
    }
    sum
}

fn revolved(sides: &[Option<Side>]) -> Brep {
    with_cx(|cx| {
        let region = Region::new(segments(sides), vec![], cx.doc.resolution()).unwrap();
        let axis = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        scx_make::revolve(&region, &axis, Turn::Full, cx)
            .unwrap()
            .body
    })
}

/// `b` shelled `t` outward, open at `open`, in both proof modes: a clean solid of volume `want`, the last returned.
fn holds(name: &str, b: &Brep, open: &[[f64; 3]], t: f64, want: f64) -> Done<Shelled> {
    let mut last = None;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let mut faces: Vec<_> = open.iter().map(|&q| face_at(b, q)).collect();
        if proofs == Proofs::Sample {
            faces.reverse();
        }
        let case = format!("{name} by {t}, {proofs:?}");
        let made = shell(b, &faces, mm(t), Join::Extend, &mut cx);
        let made = made.unwrap_or_else(|e| panic!("{case}: {e:?}"));
        let found = scx_check::check(&made.body, &mut cx, Scope::Full).unwrap();
        assert_eq!(found.class, Class::Solid, "{case}");
        assert!(found.list.is_empty(), "{case}: {:?}", found.list);
        assert!(found.undecided.is_empty(), "{case}: {:?}", found.undecided);
        let v = vol(&made.body);
        assert!((v - want).abs() < 1e-8 * want, "{case}: {v} {want}");
        last = Some(made);
    }
    last.unwrap()
}

/// The outline `v` swept `h` high, open at its sides `open`: its walls and both ends' walls.
fn swept(name: &str, v: &[[f64; 3]], h: f64, open: &[usize], t: f64) {
    let sides = outline(v);
    let body = extrude_xy(segments(&sides), 0.0, h);
    let picks: Vec<_> = open
        .iter()
        .map(|&i| sides[i].unwrap().middle())
        .map(|m| [m[0], m[1], 0.5 * h])
        .collect();
    let [a, _] = walls(&sides, open, t, false);
    let whole = vol(&body) / h;
    holds(name, &body, &picks, t, a * h + 2.0 * t * (whole + a));
}

/// The outline `v` turned about its y axis, a place on each of its sides `open`, and the volume of its shell by `t`.
fn turned(v: &[[f64; 3]], open: &[usize], t: f64) -> (Brep, Vec<[f64; 3]>, f64) {
    let sides = outline(v);
    let picks = open
        .iter()
        .map(|&i| sides[i].unwrap().middle())
        .map(|m| [m[0] * cos(0.4), m[0] * sin(0.4), m[1]])
        .collect();
    let [_, m] = walls(&sides, open, t, true);
    (revolved(&sides), picks, 2.0 * PI * m)
}

fn bar(s: f64) -> Vec<[f64; 3]> {
    vec![
        [0.0; 3],
        [20.0 * s, 0.0, 0.0],
        [20.0 * s, 10.0 * s, 2.0 * s],
        [0.0, 10.0 * s, 0.0],
    ]
}

/// The walls round a part whose section `v`, open at its sides `open`, goes round the rectangle `inner`: along its sides,
/// turned about its corners, and `flats` more over the rectangle itself.
fn framed(v: &[[f64; 3]], open: &[usize], t: f64, inner: [f64; 2], flats: f64) -> f64 {
    let [a, m] = walls(&outline(v), open, t, true);
    2.0 * (inner[0] + inner[1]) * a + 2.0 * PI * m + inner[0] * inner[1] * flats * t
}

/// A block about the z axis, its bottom at `z`, its uprights rounded `r`.
fn upright(size: [f64; 3], z: f64, r: f64) -> Brep {
    let [x, y] = [0.5 * size[0], 0.5 * size[1]];
    let b = block([-x, -y, z], size);
    let m = z + 0.5 * size[2];
    let mut b = b;
    for p in [[x, y, m], [-x, y, m], [-x, -y, m], [x, -y, m]] {
        b = fillet(&b, &[p], r);
    }
    b
}

/// `body` with every face on the exact spline copy of its surface.
fn copied(body: &Brep) -> Brep {
    let (mut budget, stop, doc) = (Budget::unlimited(), Stop::new(), Document::default());
    let mut d = body.edit();
    for f in body.faces() {
        let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
        d.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
    }
    for f in body.faces() {
        d.write_pcurves_fitting(f.id(), &doc, Proofs::Prove, &mut budget, &stop)
            .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// A boss on a round plate, its foot rounded 2: open at the plate's top, side 4.
const BOSS: [[f64; 3]; 6] = [
    [0.0; 3],
    [20.0, 0.0, 0.0],
    [20.0, 5.0, 0.0],
    [8.0, 5.0, 2.0],
    [8.0, 15.0, 0.0],
    [0.0, 15.0, 0.0],
];
/// A rod, its top rim rounded 2: open at the round, side 3.
const ROD: [[f64; 3]; 4] = [
    [0.0; 3],
    [8.0, 0.0, 0.0],
    [8.0, 15.0, 2.0],
    [0.0, 15.0, 0.0],
];
/// How far the middle of a round of 2 lies in from the two sides it touches.
const IN: f64 = 2.0 - SQRT_2;

fn moved(b: &Brep, by: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(by, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

/// #3424: 28.75 of walls along the bar and 227.891593 for each end's.
#[test]
fn a_bar_open_at_its_round_ends_its_walls_square() {
    let sides = outline(&bar(1.0));
    let [a, _] = walls(&sides, &[3], 0.5, false);
    assert!((a - 28.75).abs() < 1e-12);
    assert!((a * 40.0 + a + 199.141_592_653_6 - 1_377.891_592_653_6).abs() < 1e-9);
    for s in [0.1, 1.0, 100.0] {
        swept("bar", &bar(s), 40.0 * s, &[3], 0.5 * s);
    }
    for t in [0.1, 1.0, 2.0, 3.0] {
        swept("bar", &bar(1.0), 40.0, &[3], t);
    }
    let two = [
        [0.0; 3],
        [20.0, 0.0, 0.0],
        [20.0, 10.0, 2.0],
        [0.0, 10.0, 3.0],
    ];
    swept("one of two rounds", &two, 40.0, &[3], 0.5);
    swept("both rounds", &two, 40.0, &[3, 5], 0.5);
    let slope = [
        [0.0; 3],
        [20.0, 0.0, 0.0],
        [14.0, 10.0, 2.0],
        [0.0, 10.0, 0.0],
    ];
    swept("a leaning side", &slope, 40.0, &[3], 0.5);
}

/// #3424: beside the plate's top the boss's wall ends on the cylinder square to it.
#[test]
fn a_boss_on_an_open_plate_ends_its_wall_square() {
    for t in [0.1, 0.5, 1.0, 1.9] {
        let (b, at, want) = turned(&BOSS, &[4], t);
        holds("boss", &b, &at, t, want);
    }
    let (b, at, want) = turned(&BOSS, &[4], 0.5);
    holds("boss of splines", &copied(&b), &at, 0.5, want);
}

/// A rim's round between a flat and a cylinder or a cone.
#[test]
fn a_round_open_all_round_a_rim_ends_both_walls_square() {
    let cone = |top: f64| {
        [
            [0.0; 3],
            [8.5, 0.0, 0.0],
            [top, 15.0, 2.0],
            [0.0, 15.0, 0.0],
        ]
    };
    for t in [0.1, 0.5, 2.0, 3.0] {
        for (name, v) in [("rod", ROD), ("cone", cone(7.0)), ("flare", cone(10.0))] {
            let (b, at, want) = turned(&v, &[3], t);
            holds(name, &b, &at, t, want);
        }
    }
    let (b, at, want) = turned(&ROD, &[3], 0.5);
    holds("rod of splines", &copied(&b), &at, 0.5, want);
    let turn = Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(1.0, 2.0, 2.0), 0.7).unwrap();
    let put = |by: &Affine| {
        let at: Vec<_> = at
            .iter()
            .map(|q| by.apply(Point3::new(q[0], q[1], q[2])))
            .map(|p| [p.x, p.y, p.z])
            .collect();
        holds("rod moved", &moved(&b, by), &at, 0.5, want);
    };
    put(&turn);
    put(&Affine::reflection(Point3::new(1.0, 0.0, 0.0), Vec3::new(1.0, 2.0, 0.5)).unwrap());
}

/// An open hollow round, at a boss's foot or in a block's inside corner: neither wall runs on over it. (solidcore gives the
/// boss 346.495682, 1802.096105 and 3782.477593.)
#[test]
fn walls_end_square_beside_an_open_hollow_round() {
    let lean = [
        BOSS[0],
        BOSS[1],
        BOSS[2],
        BOSS[3],
        [6.0, 15.0, 0.0],
        BOSS[5],
    ];
    for t in [0.1, 0.5, 1.0, 1.9] {
        for (name, v) in [("foot", BOSS), ("leaning boss's foot", lean)] {
            let (b, at, want) = turned(&v, &[5], t);
            holds(name, &b, &at, t, want);
        }
        swept("inside corner", &BOSS, 40.0, &[5], t);
        let (b, at, want) = turned(&BOSS, &[4, 5], t);
        holds("foot and plate", &b, &at, t, want);
    }
    let (b, at, want) = turned(&BOSS, &[5], 0.5);
    holds("foot of splines", &copied(&b), &at, 0.5, want);
}

/// Not built: a wall no thinner than the open hollow round's radius, and one beside a flat opening that a rounded foot
/// bends down to at its other edge. Refused with the open face and the closed one, never cut slanting over the round.
#[test]
fn walls_not_ended_square_beside_an_open_hollow_round_are_refused() {
    let mut step = BOSS;
    step[2][2] = 2.0;
    let refused = |v: &[[f64; 3]], open: &[usize], t: f64| {
        let (b, at, _) = turned(v, open, t);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let faces: Vec<_> = at.iter().map(|&q| face_at(&b, q)).collect();
            let made = shell(&b, &faces, mm(t), Join::Extend, &mut cx).map(|d| vol(&d.body));
            let Err(OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
                faces: named,
                ..
            })) = made
            else {
                panic!("{open:?} by {t}, {proofs:?}: {made:?}");
            };
            let [first, second] = named[..] else {
                panic!("{named:?}");
            };
            assert!(
                faces.contains(&first) && !faces.contains(&second),
                "{named:?}"
            );
        }
    };
    // the plate's top and the foot open: only the boss's wall ends at the round
    for t in [2.0, 2.5, 3.0] {
        refused(&BOSS, &[4, 5], t);
    }
    for t in [0.1, 0.5, 1.0, 2.0, 3.0] {
        refused(&step, &[4, 5], t);
    }
}

/// A dome, open: the side's wall ends in a flat ring.
#[test]
fn an_open_dome_ends_the_side_s_wall_square() {
    let b = union(
        &cylinder([0.0; 3], [0.0, 0.0, 1.0], 5.0, 10.0),
        &sphere([0.0, 0.0, 10.0], 5.0),
    );
    let side = PI * (5.5 * 5.5 - 25.0) * 10.0;
    let want = side + PI * 5.5 * 5.5 * 0.5;
    holds("capsule", &b, &[[3.0, 0.0, 14.0]], 0.5, want);
}

/// The box with rounded uprights and rim: the whole rim open, and one of its rounds alone, which ends in the corners'.
/// One round's shell is the closed one less the slab on that round.
#[test]
fn rounds_of_a_box_open_alone_and_all_together() {
    let v = [
        [0.0; 3],
        [6.0, 0.0, 0.0],
        [6.0, 15.0, 2.0],
        [0.0, 15.0, 0.0],
    ];
    let b = fillet(
        &upright([40.0, 30.0, 15.0], 0.0, 6.0),
        &[[20.0, 0.0, 15.0]],
        2.0,
    );
    let (z, j) = (15.0 - IN, 6.0 - (6.0 - IN) * FRAC_1_SQRT_2);
    let mut rim = vec![
        [20.0 - IN, 0.0, z],
        [IN - 20.0, 0.0, z],
        [0.0, 15.0 - IN, z],
        [0.0, IN - 15.0, z],
    ];
    for [x, y] in [[1.0, 1.0], [-1.0, 1.0], [-1.0, -1.0], [1.0, -1.0]] {
        rim.push([x * (20.0 - j), y * (15.0 - j), z]);
    }
    for t in [0.5, 2.0] {
        holds("rim", &b, &rim, t, framed(&v, &[3], t, [28.0, 18.0], 2.0));
    }
    let t = 0.5;
    let closed = framed(&v, &[], t, [28.0, 18.0], 2.0);
    let ring = |r: f64| (r + t) * (r + t) - r * r;
    holds(
        "side",
        &b,
        &rim[..1],
        t,
        closed - 0.25 * PI * ring(2.0) * 18.0,
    );
    let [_, m] = outline(&v)[3].unwrap().strip(t);
    holds("corner", &b, &rim[4..5], t, closed - 0.5 * PI * m);
    // the upright's round: smooth to the sides and the corner above it, sharp to the bottom
    let k = 6.0 * (1.0 - FRAC_1_SQRT_2);
    let at = [[20.0 - k, 15.0 - k, 7.0]];
    holds("upright", &b, &at, t, closed - 0.25 * PI * ring(6.0) * 13.5);
}

/// A boss with rounded uprights: the opening's edge is lines and arcs in turn.
#[test]
fn a_boxy_boss_on_an_open_plate_ends_its_walls_square() {
    let v = [
        [0.0; 3],
        [30.0, 0.0, 0.0],
        [30.0, 5.0, 0.0],
        [6.0, 5.0, 2.0],
        [6.0, 15.0, 0.0],
        [0.0, 15.0, 0.0],
    ];
    let plate = block([-35.0, -30.0, 0.0], [70.0, 60.0, 5.0]);
    let b = fillet(
        &union(&plate, &upright([40.0, 30.0, 14.0], 1.0, 6.0)),
        &[[20.0, 0.0, 5.0]],
        2.0,
    );
    for t in [0.5, 1.5] {
        let tray = (70.0 + 2.0 * t) * (60.0 + 2.0 * t) * (5.0 + t) - 70.0 * 60.0 * 5.0;
        let want = tray + framed(&v, &[0, 2, 4], t, [28.0, 18.0], 1.0);
        holds("boxy boss", &b, &[[33.0, 0.0, 5.0]], t, want);
    }
}

/// `Changes` tells the outside from the inside, in one of two ways. Where the Boolean cuts, a closed face's id goes
/// with the wall's outside, its geometry changed, and the hollow's face is new, a part of the face it was. Where the
/// rim is written, the hollow keeps the id and the outside is new, the face's offset. Read against the surfaces.
#[test]
fn the_changes_tell_the_outside_from_the_inside() {
    for (name, (b, at, want)) in [
        ("rod", turned(&ROD, &[3], 0.5)),
        ("boss", turned(&BOSS, &[4], 0.5)),
    ] {
        let made = holds(name, &b, &at, 0.5, want);
        let open = face_at(&b, at[0]);
        for f in b.faces().map(scx_brep::Face::id).filter(|&f| f != open) {
            let faces = made.body.faces();
            let new: Vec<_> = faces
                .filter(|x| {
                    let of = made.changes.faces.origins(x.id());
                    of.is_some_and(|o| {
                        o.contains(Origin::Face(f)) || o.contains(Origin::Offset(Entity::Face(f)))
                    })
                })
                .collect();
            let [new] = new[..] else {
                panic!("{name} {f:?}: {}", new.len());
            };
            let kept = made.body.face(f).unwrap();
            let own = b.face(f).unwrap().surface();
            let of = made.changes.faces.origins(new.id()).unwrap();
            let (outside, inside) = if of.contains(Origin::Face(f)) {
                assert_eq!(made.changes.faces.touch(f), Some(Touch::Geometry));
                (kept, new)
            } else {
                (new, kept)
            };
            assert_eq!(inside.surface(), own, "{name} {f:?}");
            assert_ne!(outside.surface(), own, "{name} {f:?}");
        }
    }
}

/// What the shell says it took is enough and one less is not; a stop at the start or at any step ends it as a stop.
#[test]
fn a_short_budget_and_a_stop_come_out_as_themselves() {
    struct At<'s>(&'static str, &'s Stop);
    impl Trace for At<'_> {
        fn event(&self, event: Event) {
            if event == Event::Phase(self.0) {
                self.1.set();
            }
        }
    }
    let (b, at, _) = turned(&ROD, &[3], 0.5);
    let open = [face_at(&b, at[0])];
    let run = |limit: Option<u64>, when: &'static str, stop: &Stop| {
        let settings = limit.map_or_else(Settings::new, |l| Settings::new().with_budget(l));
        let (doc, mut scratch, at) = (Document::default(), Scratch::new(), At(when, stop));
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &at);
        shell(&b, &open, mm(0.5), Join::Extend, &mut cx)
            .map(|d| d.report.work)
            .map_err(|e| e.kind())
    };
    let work = run(None, "", &Stop::new()).unwrap();
    assert_eq!(run(Some(work), "", &Stop::new()), Ok(work));
    assert_eq!(
        run(Some(work - 1), "", &Stop::new()),
        Err(ErrorKind::Exhausted)
    );
    assert_eq!(run(Some(0), "", &Stop::new()), Err(ErrorKind::Exhausted));
    let set = Stop::new();
    set.set();
    assert_eq!(run(None, "", &set), Err(ErrorKind::Cancelled));
    for step in [
        "smooth opening: every face grown",
        "smooth opening: the open faces' slab taken off",
        "shell: the cut",
    ] {
        let stop = Stop::new();
        assert_eq!(run(None, step, &stop), Err(ErrorKind::Cancelled), "{step}");
        assert!(stop.is_set(), "{step}");
    }
}

/// All that was charged is in the shell's report, once: with the offset refused first, and with this route taken up front.
#[test]
fn a_shell_tells_all_its_work_once() {
    for (v, side) in [(&ROD[..], 3), (&BOSS[..], 5)] {
        let (b, at, _) = turned(v, &[side], 0.5);
        assert!(crate::shell_covered_pick::told_by(&b, &[face_at(&b, at[0])], 0.5) > 0);
    }
}

/// A pipe bent a quarter between two straights, the edges on its tube's circles: the bend open, whose inner half bends
/// up to the straights' walls and whose outer half bends away; and a straight open beside the bend's wall.
#[test]
fn a_bend_between_two_straights_ends_their_walls_square() {
    let (c, a, b) = (p2(20.0, 0.0), p2(23.0, 0.0), p2(17.0, 0.0));
    let round = vec![
        Segment::arc(c, a, b, Sense::Forward),
        Segment::arc(c, b, a, Sense::Forward),
    ];
    let bend = with_cx(|cx| {
        let region = Region::new(round, vec![], cx.doc.resolution()).unwrap();
        let axis = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let quarter = Turn::Partial {
            from: 0.0,
            to: 0.5 * PI,
        };
        scx_make::revolve(&region, &axis, quarter, cx).unwrap().body
    });
    let straights = [
        cylinder([20.0, -10.0, 0.0], [0.0, 1.0, 0.0], 3.0, 10.0),
        cylinder([-10.0, 20.0, 0.0], [1.0, 0.0, 0.0], 3.0, 10.0),
    ];
    let pipe = union(&union(&bend, &straights[0]), &straights[1]);
    let m = 20.0 * FRAC_1_SQRT_2;
    for t in [0.5, 2.0] {
        let ring = PI * ((3.0 + t) * (3.0 + t) - 9.0);
        let cap = PI * (3.0 + t) * (3.0 + t) * t;
        holds(
            "bend open",
            &pipe,
            &[[m, m, 3.0]],
            t,
            2.0 * (10.0 * ring + cap),
        );
        // the far end's wall is as wide as the end: the open side is carried on through it
        let want = 10.0 * ring + cap + 10.0 * PI * ring + 9.0 * PI * t;
        holds("straight open", &pipe, &[[20.0, -5.0, 3.0]], t, want);
    }
}

/// A hollow post of radius 10, its foot rounded 2.
const POST: [[f64; 3]; 6] = [
    [4.0, 0.0, 0.0],
    [20.0, 0.0, 0.0],
    [20.0, 5.0, 0.0],
    [10.0, 5.0, 2.0],
    [10.0, 15.0, 0.0],
    [4.0, 15.0, 0.0],
];

/// How the edges of a foot are stored.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Stored {
    Circles,
    Nets,
    /// Of degree 4, with a knot more.
    GeneralNets,
    /// The second half axis shorter by so much.
    Ellipses(f64),
}

/// The post of the section `v` with both edges of its foot in `pieces` pieces each, as `stored`.
fn post_in_pieces(v: &[[f64; 3]], pieces: u32, stored: Stored) -> Brep {
    let whole = with_cx(|cx| {
        let region = Region::new(segments(&outline(v)), vec![], cx.doc.resolution()).unwrap();
        let axis = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        scx_make::revolve(&region, &axis, Turn::Full, cx)
            .unwrap()
            .body
    });
    let doc = Document::default();
    let round_foot = |b: &Brep, e: &scx_brep::Edge<'_>| {
        let foot = |f: scx_brep::FaceId| matches!(b.face(f).unwrap().surface(), Surface::Torus(_));
        matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. } if c.radius().mm() > 2.0 * v[0][0])
            && e.fins().any(|f| foot(f.face))
    };
    let mut d = whole.edit();
    for e in whole.edges().filter(|e| round_foot(&whole, e)) {
        if let EdgeShape::Curve { interval, .. } = e.shape() {
            let at: Vec<_> = (1..pieces)
                .map(|k| interval.min() + interval.length() * f64::from(k) / f64::from(pieces))
                .collect();
            d.split_edge_at(e.id(), &at).unwrap();
        }
    }
    let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    if stored == Stored::Circles {
        return body;
    }
    let mut d = body.edit();
    for e in body.edges().filter(|e| round_foot(&body, e)) {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let net = || curve.nurbs_over(*interval).unwrap();
            let (curve, interval) = match (stored, curve) {
                (Stored::Ellipses(less), Curve::Circle(c)) => {
                    let short = mm(c.radius().mm() - less);
                    let round = Ellipse::new(*c.frame(), c.radius(), short, c.sense());
                    (Curve::Ellipse(round.unwrap()), *interval)
                }
                (Stored::GeneralNets, _) => {
                    let net = net().elevate(2).unwrap();
                    let at = net.domain().min() + 0.3 * net.domain().length();
                    let net = net.insert_knot(at, 1).unwrap();
                    let over = net.domain();
                    (Curve::Nurbs(Arc::new(net)), over)
                }
                _ => {
                    let net = net();
                    let over = net.domain();
                    (Curve::Nurbs(Arc::new(net)), over)
                }
            };
            d.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve { curve, interval };
        }
    }
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    for f in body.faces() {
        d.write_pcurves_fitting(f.id(), &doc, Proofs::Prove, &mut budget, &stop)
            .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// `b` shelled `t` outward with the face at `at` open is refused in both modes, with that face and a wall's.
fn refused_by_name(name: &str, b: &Brep, at: [f64; 3], t: f64) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let foot = face_at(b, at);
        let made = shell(b, &[foot], mm(t), Join::Extend, &mut cx).map(|d| vol(&d.body));
        let Err(OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces, .. })) = made
        else {
            panic!("{name}, {proofs:?}: {made:?}");
        };
        assert!(faces.len() == 2 && faces[0] == foot, "{name}: {faces:?}");
    }
}

/// The foot of a hollow post and of a leaning one open, both its edges cut into pieces, 480 of them each as straight as a line to the
/// resolution: both walls end square, by hand, also where the edges are ellipses that are circles to the resolution, or are stored
/// as nets. 480 pieces stored as nets leave the slab no side to stand on: refused by name, never built slanting (1404.647 for
/// 1367.874, clean by the full check).
#[test]
fn a_foot_cut_into_pieces_ends_its_walls_square_or_is_refused() {
    let mut lean = POST;
    lean[4][0] = 8.5;
    let all = [
        Stored::Circles,
        Stored::Ellipses(0.0),
        Stored::Ellipses(1e-8),
        Stored::Nets,
        Stored::GeneralNets,
    ];
    for (part, post, scale, pieces, stored) in [
        ("post", POST, 1.0, 4, &all[..]),
        ("leaning post", lean, 1.0, 4, &all[..]),
        (
            "small post",
            POST,
            0.01,
            480,
            &[Stored::Circles, Stored::Nets],
        ),
    ] {
        let t = 0.35 * scale;
        let v = post.map(|p| p.map(|x| x * scale));
        let sides = outline(&v);
        let want = 2.0 * PI * walls(&sides, &[5], t, true)[1];
        let m = sides[5].unwrap().middle();
        let at = [m[0], 0.0, m[1]];
        for &stored in stored {
            let b = post_in_pieces(&v, pieces, stored);
            let name = format!("{part} {stored:?}");
            if stored == Stored::Nets && pieces == 480 {
                refused_by_name(&name, &b, at, t);
            } else {
                holds(&name, &b, &[at], t, want);
            }
        }
    }
}

/// The seams 0.6131 round from the picks, and a wall near the round's radius. By hand for the boss with foot and plate
/// open: the two cylinders grown by the wall, less the part.
#[test]
fn a_seam_in_another_place_changes_nothing() {
    let turn =
        Affine::rotation(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), 0.6131).unwrap();
    let cube = |x: f64| x * x * x;
    for t in [0.35, 1.99] {
        let (b, at, want) = turned(&BOSS, &[4, 5], t);
        let r = 20.0 + t;
        let hand = PI * (r * r * (5.0 + t) - 2000.0 + cube(8.0 + t) - 512.0);
        assert!((want - hand).abs() < 1e-9 * hand, "{want} {hand}");
        holds("boss, seam turned", &moved(&b, &turn), &at, t, want);
    }
    for (v, side) in [(&ROD[..], 3), (&BOSS[..], 5), (&BOSS[..], 4)] {
        let (b, at, want) = turned(v, &[side], 0.5);
        holds("seam turned", &moved(&b, &turn), &at, 0.5, want);
    }
}

/// An opening of eight faces: a short grant ends the shell as a spent budget wherever it runs out, and a stop at any step
/// told to the trace as a stop.
#[test]
fn an_opening_of_many_faces_ends_as_the_budget_or_the_stop_does() {
    struct Nth<'s>(AtomicUsize, usize, &'s Stop);
    impl Trace for Nth<'_> {
        fn event(&self, _: Event) {
            if self.0.fetch_add(1, Ordering::Relaxed) == self.1 {
                self.2.set();
            }
        }
    }
    let b = fillet(
        &upright([40.0, 30.0, 15.0], 0.0, 6.0),
        &[[20.0, 0.0, 15.0]],
        2.0,
    );
    let level = |f: &scx_brep::Face<'_>| f.uv_box().is_some() && f.uses().count() == 4;
    let on_rim = |f: &scx_brep::Face<'_>| {
        matches!(f.surface(), Surface::Torus(_))
            || matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() < 3.0)
    };
    let open: Vec<_> = (b.faces())
        .filter(|f| level(f) && on_rim(f))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(open.len(), 8);
    let run = |limit: Option<u64>, nth: usize| {
        let settings = limit.map_or_else(Settings::new, |l| Settings::new().with_budget(l));
        let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
        let trace = Nth(AtomicUsize::new(0), nth, &stop);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &trace);
        let made = shell(&b, &open, mm(0.5), Join::Extend, &mut cx)
            .map(|d| d.report.work)
            .map_err(|e| e.kind());
        (made, trace.0.load(Ordering::Relaxed))
    };
    let (work, steps) = run(None, usize::MAX);
    let work = work.unwrap();
    assert!(steps >= 3, "{steps}");
    for k in 0..8 {
        let limit = work * k / 8;
        assert_eq!(
            run(Some(limit), usize::MAX).0,
            Err(ErrorKind::Exhausted),
            "{k}"
        );
    }
    assert_eq!(run(Some(work - 1), usize::MAX).0, Err(ErrorKind::Exhausted));
    for nth in 0..steps {
        assert_eq!(
            run(None, nth).0,
            Err(ErrorKind::Cancelled),
            "{nth} of {steps}"
        );
    }
}
