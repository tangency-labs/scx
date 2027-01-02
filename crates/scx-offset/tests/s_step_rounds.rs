// Written for solidcorex. Apache-2.0.
//! A step whose two rounds run into each other in an S, and its flats moved (#3771).
//!
//! The answer is read from the section alone: the round beside the flat that stays keeps its centre, the
//! other's stands at the sum `S` of the radii from it, `sqrt(H (2 S - H))` aside at a height `H` of the
//! step up to `S`. Higher, both are quarter circles and a wall `H - S` high stands between them.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::sc_b12::cut;
use crate::sc_b12::{
    block, counts, cylinder, extrude_in, face_at, fillet, frame, mm, p2, sound, union, vol, with_cx,
};
use scx_brep::op::{Cx, Event, NoTrace, Proofs, Scratch, Settings, Trace};
use scx_brep::{Brep, Document, FaceId, Origin, RegionId};
use scx_local::{LocalError, LocalRefusal, MoveRefusal};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::vector3d::Vec3;
use scx_offset::{BlendWhy, Join, OffsetError, OffsetUnsupported};
use scx_planar::spline::{Closure, fit_beziers};
use scx_planar::{Region, Segment, Sense};
use scx_surface::Surface;
use std::collections::BTreeSet;
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

/// The height of the lower flat.
const LOW: f64 = 10.0;

/// A step's section: the height of its lower flat, its own height, the radii of the round at its foot and
/// of the one on its edge, and how far out their centres stand.
#[derive(Clone, Copy, Debug)]
struct Section {
    low: f64,
    high: f64,
    hollow: f64,
    outer: f64,
    at_hollow: f64,
    at_outer: f64,
}

/// How far aside the two centres stand.
fn aside(high: f64, sum: f64) -> f64 {
    if high >= sum {
        sum
    } else {
        (high * (2.0 * sum - high)).sqrt()
    }
}

impl Section {
    /// The step with its joint, or its wall, at `x` where it is as high as its radii or higher.
    fn new(high: f64, outer: f64, hollow: f64, x: f64) -> Self {
        let at_outer = x - outer;
        Self {
            low: LOW,
            high,
            hollow,
            outer,
            at_outer,
            at_hollow: at_outer + aside(high, outer + hollow),
        }
    }

    /// One flat moved up by `d`, and the radius of the round beside it grown by `grow`.
    fn moved(self, lower: bool, d: f64, grow: f64) -> Self {
        let mut s = self;
        if lower {
            s.low += d;
            s.high -= d;
            s.hollow += grow;
            s.at_hollow = s.at_outer + aside(s.high, s.outer + s.hollow);
        } else {
            s.high += d;
            s.outer += grow;
            s.at_outer = s.at_hollow - aside(s.high, s.outer + s.hollow);
        }
        s
    }

    /// The angle each round turns through.
    fn turns(&self) -> f64 {
        let sum = self.hollow + self.outer;
        if self.high >= sum {
            FRAC_PI_2
        } else {
            fmath::atan2(aside(self.high, sum), sum - self.high)
        }
    }

    /// The integral of `f` of the step's reach over its height.
    fn over(&self, f: impl Fn(f64) -> f64) -> f64 {
        let end = self.turns();
        let simpson = |g: &dyn Fn(f64) -> f64| {
            let n = 400;
            let h = end / f64::from(n);
            let inner = (1..n).map(|i| g(f64::from(i) * h) * if i % 2 == 0 { 2.0 } else { 4.0 });
            (g(0.0) + g(end) + inner.sum::<f64>()) * h / 3.0
        };
        let hollow =
            |t: f64| f(self.at_hollow - self.hollow * fmath::sin(t)) * self.hollow * fmath::sin(t);
        let outer =
            |t: f64| f(self.at_outer + self.outer * fmath::sin(t)) * self.outer * fmath::sin(t);
        let wall = (self.high - self.hollow - self.outer).max(0.0);
        simpson(&hollow) + simpson(&outer) + wall * f(self.at_outer + self.outer)
    }

    /// A point of each round's middle: the hollow one's and the outer one's, as reach and height.
    fn middles(&self) -> [[f64; 2]; 2] {
        let (s, c) = fmath::sin_cos(self.turns() / 2.0);
        [
            [
                self.at_hollow - self.hollow * s,
                self.low + self.hollow * (1.0 - c),
            ],
            [
                self.at_outer + self.outer * s,
                self.low + self.high - self.outer * (1.0 - c),
            ],
        ]
    }
}

/// What the section is a section of.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Shape {
    /// A step 30 long on a block 40 wide.
    Step,
    /// A round boss of radius 12 on a plate 60 by 60.
    Boss,
    /// A round pocket of radius 14 in it: the section seen from the outside in.
    Pocket,
}

/// The sum of a pocket's radius and the reach of its section.
const MIRROR: f64 = 26.0;

impl Shape {
    fn section(self, high: f64, outer: f64, hollow: f64) -> Section {
        let x = if self == Self::Step { 20.0 } else { 12.0 };
        Section::new(high, outer, hollow, x)
    }

    fn body(self, s: &Section) -> Brep {
        let (sum, top) = (s.outer + s.hollow, s.low + s.high);
        assert!(s.high >= sum || self == Self::Step);
        match self {
            Self::Step => {
                let (turn, up) = (s.turns(), s.low + s.high - s.outer);
                let (sin, cos) = fmath::sin_cos(turn);
                let outer = p2(s.at_outer + s.outer * sin, up + s.outer * cos);
                let hollow = p2(s.at_hollow - s.hollow * sin, s.low + s.hollow * (1.0 - cos));
                let line = |a: [f64; 2], b: [f64; 2]| Segment::line(p2(a[0], a[1]), p2(b[0], b[1]));
                let mut all = vec![
                    line([0.0, 0.0], [40.0, 0.0]),
                    line([40.0, 0.0], [40.0, s.low]),
                    line([40.0, s.low], [s.at_hollow, s.low]),
                    Segment::arc(
                        p2(s.at_hollow, s.low + s.hollow),
                        p2(s.at_hollow, s.low),
                        hollow,
                        Sense::Reversed,
                    ),
                ];
                if s.high > sum {
                    all.push(Segment::line(hollow, outer));
                }
                let from = if s.high > sum { outer } else { hollow };
                all.extend([
                    Segment::arc(
                        p2(s.at_outer, up),
                        from,
                        p2(s.at_outer, top),
                        Sense::Forward,
                    ),
                    line([s.at_outer, top], [0.0, top]),
                    line([0.0, top], [0.0, 0.0]),
                ]);
                let across = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
                extrude_in(&across, all, Vec::new(), -30.0, 0.0)
            }
            Self::Boss => {
                let b = union(
                    &block([-30.0, -30.0, 0.0], [60.0, 60.0, s.low]),
                    &cylinder([0.0, 0.0, 5.0], [0.0, 0.0, 1.0], 12.0, top - 5.0),
                );
                let b = fillet(&b, &[[12.0, 0.0, top]], s.outer);
                fillet(&b, &[[12.0, 0.0, s.low]], s.hollow)
            }
            Self::Pocket => {
                let b = cut(
                    &block([-30.0, -30.0, 0.0], [60.0, 60.0, top]),
                    &cylinder([0.0, 0.0, s.low], [0.0, 0.0, 1.0], 14.0, 40.0),
                );
                let b = fillet(&b, &[[14.0, 0.0, top]], s.outer);
                fillet(&b, &[[14.0, 0.0, s.low]], s.hollow)
            }
        }
    }

    fn volume(self, s: &Section) -> f64 {
        match self {
            Self::Step => 30.0 * (40.0 * s.low + s.over(|x| x)),
            Self::Boss => 3600.0 * s.low + s.over(|x| PI * x * x),
            Self::Pocket => 3600.0 * (s.low + s.high) - s.over(|x| PI * fmath::powi(MIRROR - x, 2)),
        }
    }

    fn at(self, [x, z]: [f64; 2]) -> [f64; 3] {
        match self {
            Self::Step => [x, 15.0, z],
            Self::Boss => [x * FRAC_1_SQRT_2, x * FRAC_1_SQRT_2, z],
            Self::Pocket => {
                let r = MIRROR - x;
                [r * FRAC_1_SQRT_2, r * FRAC_1_SQRT_2, z]
            }
        }
    }

    /// The lower flat and the upper one, the hollow round and the outer one.
    fn faces(self, b: &Brep, s: &Section) -> [FaceId; 4] {
        let [low, high] = match self {
            Self::Step => [39.0, 1.0],
            Self::Boss => [24.0, 0.5],
            Self::Pocket => [MIRROR - 0.5, MIRROR - 25.0],
        };
        let [hollow, outer] = s.middles();
        [[low, s.low], [high, s.low + s.high], hollow, outer].map(|p| face_at(b, self.at(p)))
    }
}

type Made = Result<(Brep, scx_brep::Changes), OffsetError>;

fn offset(b: &Brep, asks: &[(FaceId, f64)]) -> Made {
    let asks: Vec<_> = asks.iter().map(|&(f, d)| (f, mm(d))).collect();
    with_cx(|cx| scx_offset::offset_faces(b, &asks, Join::Extend, cx)).map(|d| (d.body, d.changes))
}

/// The radii of the rounds `faces`.
fn radii(b: &Brep, faces: [FaceId; 2]) -> [f64; 2] {
    faces.map(|f| match b.face(f).unwrap().surface() {
        Surface::Cylinder(c) => c.radius().mm(),
        Surface::Torus(t) => t.minor().mm(),
        s => panic!("{s:?}"),
    })
}

/// `made` is `shape` with the section `s`, its flats and rounds the faces `was`; a wall is new, made along
/// the edge the rounds met in.
fn is(case: &str, shape: Shape, (was, before): ([FaceId; 4], usize), made: Made, s: &Section) {
    let (b, changes) = made.unwrap_or_else(|e| panic!("{case}: {e:?}"));
    sound(case, &b);
    let want = shape.volume(s);
    assert!(
        (vol(&b) - want).abs() < 1e-7,
        "{case}: {} for {want}",
        vol(&b)
    );
    assert_eq!(shape.faces(&b, s), was, "{case}: the faces keep their ids");
    let r = radii(&b, [was[2], was[3]]);
    assert!((r[0] - s.hollow).abs() + (r[1] - s.outer).abs() < 1e-9);
    let wall = s.high - s.hollow - s.outer;
    let more = usize::from(wall > 1e-6);
    assert_eq!(counts(&b)[0], before + more, "{case}");
    if more == 1 {
        let height = s.low + s.hollow + wall / 2.0;
        let wall = face_at(&b, shape.at([s.at_outer + s.outer, height]));
        let of = changes.faces.origins(wall);
        let along = of.is_some_and(|o| o.iter().all(|o| matches!(o, Origin::Edge(_))));
        assert!(along, "{case}: {of:?}");
    }
}

/// One flat of the `shape` moved up by `d` from the section `s`.
fn moves(shape: Shape, s: &Section, lower: bool, d: f64) {
    let case = format!("{shape:?} {s:?} lower {lower} by {d}");
    let b = shape.body(s);
    let was = shape.faces(&b, s);
    let made = offset(&b, &[(was[usize::from(!lower)], d)]);
    is(
        &case,
        shape,
        (was, counts(&b)[0]),
        made,
        &s.moved(lower, d, 0.0),
    );
}

#[test]
fn either_flat_moves_both_ways() {
    for r in [3.0, 5.0] {
        let s = Shape::Step.section(2.0 * r, r, r);
        for lower in [true, false] {
            for d in [-1.5, -0.4, 0.4, 1.5] {
                moves(Shape::Step, &s, lower, d);
            }
        }
    }
}

#[test]
fn unlike_radii_and_a_boss_and_a_pocket() {
    for shape in [Shape::Step, Shape::Boss, Shape::Pocket] {
        for (outer, hollow) in [(3.0, 3.0), (5.0, 3.0), (3.0, 5.0)] {
            let s = shape.section(outer + hollow, outer, hollow);
            for lower in [true, false] {
                for d in [-3.5, -1.5, 1.5, 3.5] {
                    moves(shape, &s, lower, d);
                }
            }
        }
    }
}

/// A step lower than its radii: apart it rolls on first, and opens at their sum.
#[test]
fn a_low_step_rolls_on_and_then_opens() {
    for (outer, hollow) in [(3.0, 3.0), (5.0, 3.0), (3.0, 5.0)] {
        let sum = outer + hollow;
        let s = Shape::Step.section(sum - 2.0, outer, hollow);
        for lower in [true, false] {
            // apart by: less than what it is low by, exactly that, and more
            for d in [1.0, 2.0, 3.5, -1.0] {
                moves(Shape::Step, &s, lower, if lower { -d } else { d });
            }
        }
    }
}

/// A wall one resolution high is made; a thinner one is none, and both are sound.
#[test]
fn the_least_wall() {
    let s = Shape::Step.section(6.0, 3.0, 3.0);
    let b = Shape::Step.body(&s);
    let was = Shape::Step.faces(&b, &s);
    for (d, more) in [(1.0e-5, 1), (0.9e-5, 0), (1.1e-5, 1)] {
        for lower in [true, false] {
            let up = if lower { -d } else { d };
            let (made, _) = offset(&b, &[(was[usize::from(!lower)], up)]).unwrap();
            sound("the least wall", &made);
            assert_eq!(counts(&made)[0], counts(&b)[0] + more, "{d} lower {lower}");
            let want = Shape::Step.volume(&s.moved(lower, up, 0.0));
            assert!((vol(&made) - want).abs() < 1e-7, "{d}");
        }
    }
}

/// A picked round is made again at the radius it is dragged to, as on a step with a wall: `r + d` for the
/// hollow one, `r - d` for the outer, `d` up. It rolls on or a wall opens, with its flat or alone.
#[test]
fn a_picked_round_takes_its_new_radius() {
    for shape in [Shape::Step, Shape::Boss, Shape::Pocket] {
        let s = shape.section(6.0, 3.0, 3.0);
        let b = shape.body(&s);
        let was = shape.faces(&b, &s);
        for lower in [true, false] {
            let (flat, round) = if lower {
                (was[0], was[2])
            } else {
                (was[1], was[3])
            };
            for d in [-1.0, 1.0] {
                let grow = if lower { d } else { -d };
                let with = |flat_by: f64, asks: &[(FaceId, f64)]| {
                    let case = format!("{shape:?} lower {lower} picked by {d}, {flat_by}");
                    let made = offset(&b, asks);
                    let s = s.moved(lower, flat_by, grow);
                    is(&case, shape, (was, counts(&b)[0]), made, &s);
                };
                with(d, &[(flat, d), (round, d)]);
                with(0.0, &[(round, d)]);
            }
        }
    }
}

/// Both flats: alike they take the step along; apart from an upright joint each round goes with its own;
/// anything else would shift a round sideways, and is refused whichever is picked first.
#[test]
fn both_flats_at_once() {
    let upright = Shape::Step.section(6.0, 3.0, 3.0);
    let low = Shape::Step.section(4.0, 3.0, 3.0);
    for (s, by, builds) in [
        (upright, [1.0, 1.0], true),
        (low, [-1.0, -1.0], true),
        (upright, [-1.0, 0.5], true),
        (upright, [-1.0, -0.5], true),
        (upright, [0.5, -0.5], false),
        (upright, [1.0, 0.5], false),
        (low, [-0.5, 0.5], false),
        (low, [-2.0, 2.0], false),
        (low, [0.5, -0.5], false),
    ] {
        let b = Shape::Step.body(&s);
        let was = Shape::Step.faces(&b, &s);
        for turned in [false, true] {
            let mut asks = [(was[0], by[0]), (was[1], by[1])];
            if turned {
                asks.reverse();
            }
            let made = offset(&b, &asks);
            if builds {
                let mut s = s;
                s.low += by[0];
                s.high += by[1] - by[0];
                is(
                    &format!("both {by:?}"),
                    Shape::Step,
                    (was, counts(&b)[0]),
                    made,
                    &s,
                );
            } else {
                assert!(
                    matches!(
                        made,
                        Err(OffsetError::Unsupported(OffsetUnsupported::Blend {
                            why: BlendWhy::WhichHolds,
                            ..
                        }))
                    ),
                    "{by:?}: {made:?}"
                );
            }
        }
    }
}

/// The step used up: the flats meet, or pass.
#[test]
fn flats_that_close_up_are_refused() {
    let s = Shape::Step.section(6.0, 3.0, 3.0);
    let b = Shape::Step.body(&s);
    let was = Shape::Step.faces(&b, &s);
    for d in [6.0, 7.0] {
        for ask in [(was[0], d), (was[1], -d)] {
            let made = offset(&b, &[ask]);
            assert!(made.is_err(), "{ask:?}");
        }
    }
}

/// The direct move and Transform Face: with the flat alone, and with its round.
#[test]
fn the_other_moves_of_a_flat() {
    let by = |d| scx_local::Motion::Translate(Vec3::new(0.0, 0.0, d));
    for shape in [Shape::Step, Shape::Boss, Shape::Pocket] {
        for (outer, hollow) in [(3.0, 3.0), (5.0, 3.0), (3.0, 5.0)] {
            let s = shape.section(outer + hollow, outer, hollow);
            let b = shape.body(&s);
            let was = shape.faces(&b, &s);
            for lower in [true, false] {
                let (flat, round) = if lower {
                    (was[0], was[2])
                } else {
                    (was[1], was[3])
                };
                for d in [-1.5, -0.4, 0.4, 1.5] {
                    let want = s.moved(lower, d, 0.0);
                    for picks in [vec![flat], vec![flat, round], vec![round, flat]] {
                        let case =
                            format!("{shape:?} {outer} {hollow} lower {lower} by {d}: {picks:?}");
                        let made =
                            with_cx(|cx| scx_offset::direct::move_faces(&b, &picks, by(d), cx));
                        let made = made.map(|m| (m.body, m.changes));
                        is(&case, shape, (was, counts(&b)[0]), made, &want);
                    }
                    if lower {
                        let case = format!("{shape:?} {outer} {hollow} transformed by {d}");
                        let made = with_cx(|cx| scx_local::move_faces(&b, &[flat], by(d), cx));
                        let made = made
                            .map(|m| (m.body, m.changes))
                            .map_err(OffsetError::Local);
                        is(&case, shape, (was, counts(&b)[0]), made, &want);
                    }
                }
            }
        }
    }
}

/// `b` with each of `faces` on the net of its surface.
fn on_nets(b: &Brep, faces: &[FaceId]) -> Brep {
    faces.iter().fold(b.clone(), |b, &f| {
        let doc = Document::default();
        let mut draft = b.edit();
        let face = b.face(f).unwrap();
        let net = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(net));
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        draft
            .write_pcurves_fitting(f, &doc, Proofs::Prove, &mut budget, &stop)
            .unwrap();
        draft.finish(&doc).unwrap().0
    })
}

/// Transform Face with an offset of the lower flat, and with the same move given as a vector: its round goes along, with a wall 1 high
/// beside it or none, whichever of the two rounds and flats are stored as spline copies (#3891). So does the round
/// on the rim of the upper flat of a boss or a pocket with the wall between (#2695). Without the wall, and on a step, whose
/// outside round is straight, the offset upper flat is refused with its round by name in every form.
#[test]
fn a_flat_offset_by_transform_face_takes_its_round_along() {
    for shape in [Shape::Step, Shape::Boss, Shape::Pocket] {
        for high in [6.0, 7.0] {
            let s = shape.section(high, 3.0, 3.0);
            let plain = shape.body(&s);
            let was = shape.faces(&plain, &s);
            let forms = [
                plain.clone(),
                on_nets(&plain, &was[2..3]),
                on_nets(&plain, &was[3..4]),
                on_nets(&plain, &was[2..4]),
                on_nets(&plain, &was),
            ];
            for (form, b) in forms.iter().enumerate() {
                for d in [-0.4, 0.4] {
                    let by = scx_local::Motion::Offset(mm(d));
                    let case = format!("{shape:?} {high} high, form {form}, by {d}");
                    let level = scx_local::Motion::Translate(Vec3::new(0.0, 0.0, d));
                    for by in [by, level] {
                        let made = with_cx(|cx| scx_local::move_faces(b, &[was[0]], by, cx))
                            .unwrap_or_else(|e| panic!("{case}, {by:?}: {e:?}"));
                        sound(&case, &made.body);
                        let want = shape.volume(&s.moved(true, d, 0.0));
                        assert!(
                            (vol(&made.body) - want).abs() < 3e-4,
                            "{case}, {by:?}: {} for {want}",
                            vol(&made.body)
                        );
                    }
                    // (a straight round on an edge stays where a translation moves the flat beside it)
                    let ways = if shape == Shape::Step { 1 } else { 2 };
                    for by in &[by, level][..ways] {
                        let made = with_cx(|cx| scx_local::move_faces(b, &[was[1]], *by, cx));
                        if shape != Shape::Step && high > 6.0 {
                            let made = made.unwrap_or_else(|e| panic!("{case}, {by:?}: {e:?}"));
                            sound(&case, &made.body);
                            assert_eq!(counts(&made.body), counts(b), "{case}, {by:?}");
                            let (got, want) =
                                (vol(&made.body), shape.volume(&s.moved(false, d, 0.0)));
                            assert!(
                                (got - want).abs() < 1e-6,
                                "{case}, {by:?}: {got} for {want}"
                            );
                            continue;
                        }
                        let LocalError::Refused(LocalRefusal::Move(MoveRefusal::TouchesBlend {
                            faces,
                        })) = made.map(|m| vol(&m.body)).unwrap_err()
                        else {
                            panic!("{case}, {by:?}: refused, but not by name");
                        };
                        assert_eq!(faces, [was[3]], "{case}, {by:?}");
                    }
                }
            }
        }
    }
}

/// The upper flat of a boss or a pocket lowered by Transform Face until the wall 1 high under its round is used up, and
/// past there: the right body while the wall stays, and refused from then on (#2695).
#[test]
fn a_rim_round_lowered_past_its_wall_is_refused() {
    for shape in [Shape::Boss, Shape::Pocket] {
        let s = shape.section(7.0, 3.0, 3.0);
        let plain = shape.body(&s);
        let was = shape.faces(&plain, &s);
        for (form, b) in [plain.clone(), on_nets(&plain, &was)].iter().enumerate() {
            for d in [
                0.9, 0.999, 0.999_98, 1.0, 1.000_02, 1.001, 1.5, 3.0, 5.0, 6.5, 7.0, 8.0,
            ] {
                for by in [
                    scx_local::Motion::Offset(mm(-d)),
                    scx_local::Motion::Translate(Vec3::new(0.0, 0.0, -d)),
                ] {
                    let case = format!("{shape:?}, form {form}, {by:?}");
                    let made = with_cx(|cx| scx_local::move_faces(b, &[was[1]], by, cx));
                    match made {
                        Ok(m) => {
                            sound(&case, &m.body);
                            let (got, want) =
                                (vol(&m.body), shape.volume(&s.moved(false, -d, 0.0)));
                            assert!(
                                d < 1.0 && (got - want).abs() < 1e-6,
                                "{case}: {got} for {want}"
                            );
                        }
                        Err(e) => {
                            assert!(d >= 1.0 && e.kind() != ErrorKind::Defect, "{case}: {e:?}");
                        }
                    }
                }
            }
        }
    }
}

/// A flat dragged until the short wall between its round and the next is used up, and past there: the body Offset
/// Face builds, with the same faces under the same ids, whether the round is picked with the flat or not (#3892).
/// Just before, the wall stays.
#[test]
fn a_flat_dragged_past_a_short_wall_rolls_its_round_on_the_next() {
    let mut wrong = Vec::new();
    for shape in [Shape::Step, Shape::Boss, Shape::Pocket] {
        for (outer, hollow) in [(3.0, 3.0), (5.0, 3.0), (3.0, 5.0)] {
            for wall in [1.0, 0.4] {
                let s = shape.section(outer + hollow + wall, outer, hollow);
                let b = shape.body(&s);
                let was = shape.faces(&b, &s);
                for lower in [true, false] {
                    let (flat, round) = (was[usize::from(!lower)], was[2 + usize::from(!lower)]);
                    for (by, gone) in [
                        (wall - 0.1, 0),
                        (wall - 1.1e-5, 0),
                        (wall - 0.9e-5, 1),
                        (wall, 1),
                        (wall + 1e-3, 1),
                        (wall + 0.5, 1),
                        (wall + 2.0, 1),
                    ] {
                        let by = if lower { by } else { -by };
                        let case =
                            format!("{shape:?} {outer} {hollow} wall {wall} low {lower} by {by}");
                        let want = shape.volume(&s.moved(lower, by, 0.0));
                        let to = scx_local::Motion::Translate(Vec3::new(0.0, 0.0, by));
                        let ids = |m: &Brep| m.faces().map(scx_brep::Face::id).collect::<Vec<_>>();
                        let known = offset(&b, &[(flat, by)]).map(|m| ids(&m.0));
                        let both = [vec![flat], vec![round, flat]];
                        // (a round picked beside a wall that stays is refused)
                        for picks in &both[..=gone] {
                            let made =
                                with_cx(|cx| scx_offset::direct::move_faces(&b, picks, to, cx));
                            match made {
                                Ok(m) => {
                                    sound(&case, &m.body);
                                    let faces = counts(&b)[0] - counts(&m.body)[0];
                                    let off = vol(&m.body) - want;
                                    let alike = gone == 0
                                        || known.as_ref().is_ok_and(|k| *k == ids(&m.body));
                                    if faces != gone || off.abs() > 1e-6 || !alike {
                                        wrong.push(format!("{case} {}: {faces} gone, off {off:e}, as offset {alike}", picks.len()));
                                    }
                                }
                                // (a wall a hair over the resolution should stay, and is refused so far)
                                Err(e) if gone == 0 && by.abs() > wall - 1e-4 => {
                                    assert_ne!(e.kind(), ErrorKind::Defect, "{case}: {e:?}");
                                }
                                Err(e) => wrong.push(format!(
                                    "{case} {}: {e:?}, offset {}",
                                    picks.len(),
                                    known.is_ok()
                                )),
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} {wrong:#?}", wrong.len());
}

/// The same drag with the rounds, the flats, the wall or all faces on spline copies: the body the planes, cylinders
/// and tori give, with its faces under the same ids. Before the wall is used up
/// the general move makes it, or refuses it where the flats or the wall are on nets.
#[test]
fn a_short_wall_on_nets_is_used_up_as_on_the_surfaces() {
    let mut wrong = Vec::new();
    for shape in [Shape::Step, Shape::Boss, Shape::Pocket] {
        let s = shape.section(7.0, 3.0, 3.0);
        let plain = shape.body(&s);
        let was = shape.faces(&plain, &s);
        let across = |f: FaceId| -> BTreeSet<FaceId> {
            let uses = plain.face(f).unwrap().uses();
            uses.flat_map(|u| u.edge().fins().map(|n| n.face).collect::<Vec<_>>())
                .collect()
        };
        // (a step's ends lie beside both rounds too)
        let level = |&f: &FaceId| match plain.face(f).unwrap().surface() {
            Surface::Plane(p) => p.frame().z().as_vec().x.abs() > 0.5,
            s => matches!(s, Surface::Cylinder(_)),
        };
        let both = across(was[2]);
        let wall: Vec<FaceId> = both.intersection(&across(was[3])).copied().collect();
        let wall: Vec<FaceId> = wall
            .into_iter()
            .filter(|f| !was.contains(f) && level(f))
            .collect();
        assert_eq!(wall.len(), 1, "{shape:?}");
        let all: Vec<FaceId> = plain.faces().map(scx_brep::Face::id).collect();
        let forms = [&was[..2], &was[2..3], &was[3..4], &was[2..4], &wall, &all];
        let ids = |m: &Brep| m.faces().map(scx_brep::Face::id).collect::<Vec<_>>();
        for (form, nets) in forms.into_iter().enumerate() {
            let b = on_nets(&plain, nets);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for (lower, by) in [(true, 1.5), (false, -1.5), (true, 0.5), (false, -0.5)] {
                    let case = format!("{shape:?} form {form} {proofs:?} low {lower} by {by}");
                    let to = scx_local::Motion::Translate(Vec3::new(0.0, 0.0, by));
                    let want = shape.volume(&s.moved(lower, by, 0.0));
                    let run = |b: &Brep| {
                        let doc = Document::default();
                        let settings = Settings::new().with_proofs(proofs);
                        let (mut scratch, stop) = (Scratch::new(), Stop::new());
                        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                        let pick = [was[usize::from(!lower)]];
                        scx_offset::direct::move_faces(b, &pick, to, &mut cx)
                    };
                    let known = ids(&run(&plain).unwrap().body);
                    match run(&b) {
                        Ok(m) => {
                            sound(&case, &m.body);
                            let off = vol(&m.body) - want;
                            // (a flat's net is fitted by the general move)
                            let (stays, near) = (by.abs() < 1.0, off.abs() <= 1e-6);
                            let fitted = stays && form == 0 && off.abs() < 1e-5;
                            if !(near || fitted) || !stays && ids(&m.body) != known {
                                wrong.push(format!("{case}: off {off:e}, {:?}", counts(&m.body)));
                            }
                        }
                        // (beside a wall that stays the general move refuses some flats and walls on nets so far)
                        Err(e) if [0, 4, 5].contains(&form) && by.abs() < 1.0 => {
                            assert_ne!(e.kind(), ErrorKind::Defect, "{case}: {e:?}");
                        }
                        Err(e) => wrong.push(format!("{case}: {e:?}")),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} {wrong:#?}", wrong.len());
}

/// Both flats moved alike keep the wall between their rounds, however far they go.
#[test]
fn a_short_wall_moved_with_both_flats_stays() {
    for shape in [Shape::Step, Shape::Boss, Shape::Pocket] {
        let s = shape.section(7.0, 3.0, 3.0);
        let b = shape.body(&s);
        let was = shape.faces(&b, &s);
        for d in [-2.0, 2.0] {
            let to = scx_local::Motion::Translate(Vec3::new(0.0, 0.0, d));
            let case = format!("{shape:?} by {d}");
            let made = with_cx(|cx| scx_offset::direct::move_faces(&b, &was[..2], to, cx))
                .unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &made.body);
            assert_eq!(counts(&made.body), counts(&b), "{case}");
        }
    }
}

/// The rounds on spline copies of their cylinders and tori, one or both, proved and sampled: the same bodies.
#[test]
fn rounds_on_nets_move_as_the_surfaces_do() {
    for shape in [Shape::Step, Shape::Boss, Shape::Pocket] {
        let s = shape.section(6.0, 3.0, 3.0);
        let plain = shape.body(&s);
        let was = shape.faces(&plain, &s);
        for nets in [&was[2..3], &was[3..4], &was[2..4]] {
            let b = on_nets(&plain, nets);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for (lower, d) in [(true, -1.5), (true, 1.5), (false, -1.5), (false, 1.5)] {
                    let doc = Document::default();
                    let settings = Settings::new().with_proofs(proofs);
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let asks = [(was[usize::from(!lower)], mm(d))];
                    let made = scx_offset::offset_faces(&b, &asks, Join::Extend, &mut cx);
                    let made = made.map(|m| (m.body, m.changes));
                    let case = format!("{shape:?} nets {nets:?} {proofs:?} lower {lower} by {d}");
                    is(
                        &case,
                        shape,
                        (was, counts(&b)[0]),
                        made,
                        &s.moved(lower, d, 0.0),
                    );
                }
            }
        }
    }
}

/// A picked round on a spline copy, with its flat or alone, is made as the one on its own surface.
#[test]
fn a_picked_round_on_a_net_takes_its_new_radius() {
    for shape in [Shape::Step, Shape::Boss, Shape::Pocket] {
        let s = shape.section(6.0, 3.0, 3.0);
        let plain = shape.body(&s);
        let was = shape.faces(&plain, &s);
        for nets in [&was[2..3], &was[3..4], &was[2..4]] {
            let b = on_nets(&plain, nets);
            for (lower, d) in [(true, -1.0), (true, 1.0), (false, -1.0), (false, 1.0)] {
                let (flat, round, grow) = if lower {
                    (was[0], was[2], d)
                } else {
                    (was[1], was[3], -d)
                };
                let case = format!("{shape:?} nets {nets:?} lower {lower} picked by {d}");
                let with = offset(&b, &[(round, d), (flat, d)]);
                let want = s.moved(lower, d, grow);
                is(&case, shape, (was, counts(&b)[0]), with, &want);
                let alone = offset(&b, &[(round, d)]);
                let want = s.moved(lower, 0.0, grow);
                is(&case, shape, (was, counts(&b)[0]), alone, &want);
            }
        }
    }
}

/// Moved along its own normal by the direct move, a round picked without the one it runs into would part
/// from that: refused by name, on its surface or a net, with its flat or alone.
#[test]
fn a_round_moved_along_its_normal_alone_is_refused() {
    use scx_local::Motion;
    for shape in [Shape::Step, Shape::Boss, Shape::Pocket] {
        for (outer, hollow) in [(3.0, 3.0), (5.0, 3.0), (3.0, 5.0)] {
            let s = shape.section(outer + hollow, outer, hollow);
            let plain = shape.body(&s);
            let was = shape.faces(&plain, &s);
            for b in [on_nets(&plain, &was[2..4]), plain] {
                for (flat, round) in [(was[0], was[2]), (was[1], was[3])] {
                    for d in [-0.4, 0.4] {
                        for picks in [vec![flat, round], vec![round, flat], vec![round]] {
                            let by = Motion::Offset(mm(d));
                            let made =
                                with_cx(|cx| scx_offset::direct::move_faces(&b, &picks, by, cx));
                            let Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
                                MoveRefusal::TouchesBlend { faces },
                            )))) = made
                            else {
                                panic!("{shape:?} {outer} {hollow} {picks:?} by {d}: {made:?}");
                            };
                            assert_eq!(faces, [round]);
                        }
                    }
                }
            }
        }
    }
}

/// A move on a body: the one made and the work reported.
type Op<'a> = &'a dyn Fn(&Brep, &mut Cx<'_>) -> Result<(Brep, u64), OffsetError>;

/// Sets the stop at the event `at`, and counts them.
struct StopAt<'a> {
    stop: &'a Stop,
    at: usize,
    seen: AtomicUsize,
}

impl Trace for StopAt<'_> {
    fn event(&self, _: Event) {
        if self.seen.fetch_add(1, Ordering::Relaxed) == self.at {
            self.stop.set();
        }
    }
}

/// On any grant each move is the right body or the budget's refusal: what it reports is enough, and one unit
/// less is not. (Transform Face's replacement sets more aside than it reports: there twice that is enough.)
/// A stop set before a move or at any of its events is heard. The drag also where it uses a short wall up.
#[test]
fn a_short_grant_and_a_stop_come_out_as_themselves() {
    for (high, d) in [(6.0, -1.5), (7.0, 1.5)] {
        let shape = Shape::Boss;
        let s = shape.section(high, 3.0, 3.0);
        let plain = shape.body(&s);
        let was = shape.faces(&plain, &s);
        let want = shape.volume(&s.moved(true, d, 0.0));
        let by = scx_local::Motion::Translate(Vec3::new(0.0, 0.0, d));
        let ops: [(&str, Op<'_>); 3] = [
            ("offset", &|b, cx| {
                let asks = [(was[0], mm(d))];
                scx_offset::offset_faces(b, &asks, Join::Extend, cx)
                    .map(|d| (d.body, d.report.work))
            }),
            ("direct", &|b, cx| {
                let done = scx_offset::direct::move_faces(b, &[was[0]], by, cx);
                done.map(|d| (d.body, d.report.work))
            }),
            ("transform", &|b, cx| {
                let done = scx_local::move_faces(b, &[was[0]], by, cx);
                done.map(|d| (d.body, d.report.work))
                    .map_err(OffsetError::Local)
            }),
        ];
        for b in [&plain, &on_nets(&plain, &was[2..4])] {
            for (name, op) in ops {
                if high > 6.0 && name != "direct" {
                    continue;
                }
                let on = |grant: u64, stop: &Stop, trace: &dyn Trace| {
                    let doc = Document::default();
                    let settings = Settings::new().with_budget(grant);
                    let mut scratch = Scratch::new();
                    op(b, &mut Cx::new(&doc, &settings, &mut scratch, stop, trace))
                };
                let (_, work) = on(1 << 40, &Stop::new(), &NoTrace).unwrap();
                let grants = (0..=40).chain((1..40).map(|i| work * i / 40));
                let enough = if name == "transform" { 2 * work } else { work };
                for grant in grants.chain([work - 1, enough]) {
                    match on(grant, &Stop::new(), &NoTrace) {
                        Ok((made, spent)) => {
                            assert!(
                                spent <= grant && grant == enough,
                                "{name} {grant} of {work}"
                            );
                            assert!((vol(&made) - want).abs() < 1e-7, "{name} {grant}");
                        }
                        Err(e) => {
                            assert_eq!(e.kind(), ErrorKind::Exhausted, "{name} {grant}: {e:?}");
                            assert!(grant < work, "{name} {grant} of {work}");
                        }
                    }
                }
                let stop = Stop::new();
                stop.set();
                let early = on(1 << 40, &stop, &NoTrace).unwrap_err();
                assert_eq!(early.kind(), ErrorKind::Cancelled, "{name}: {early:?}");
                for at in 0.. {
                    let stop = Stop::new();
                    let trace = StopAt {
                        stop: &stop,
                        at,
                        seen: AtomicUsize::new(0),
                    };
                    let made = on(1 << 40, &stop, &trace);
                    if !stop.is_set() {
                        break;
                    }
                    if let Err(e) = made {
                        assert_eq!(e.kind(), ErrorKind::Cancelled, "{name} event {at}: {e:?}");
                    }
                }
            }
        }
    }
}

/// A step round a rounded corner of its plan, rounds in an S on both sides and round the corner: the flats
/// moved closer, each chain of rounds rolls along the other. Moved apart, a wall would have to open along the
/// whole chain, which is refused: no body whose rounds undercut the step.
#[test]
fn an_s_round_a_corner_of_the_plan() {
    let (a, c, rho) = (14.0, 10.0, 11.0);
    for (outer, hollow) in [(3.0, 3.0), (5.0, 3.0), (3.0, 5.0)] {
        let s = Section::new(outer + hollow, outer, hollow, rho);
        let top = s.low + s.high;
        let q = FRAC_1_SQRT_2 * rho;
        let b = union(
            &block([0.0; 3], [50.0, 50.0, s.low]),
            &block([0.0; 3], [a + rho, c + rho, top]),
        );
        let b = fillet(&b, &[[a + rho, c + rho, s.low + s.high / 2.0]], rho);
        let rim = |z| [[a + rho, 5.0, z], [a + q, c + q, z], [5.0, c + rho, z]];
        let b = fillet(&fillet(&b, &rim(top), outer), &rim(s.low), hollow);
        let volume =
            |s: &Section| 2500.0 * s.low + s.over(|x| a * c + (a + c) * x + PI * x * x / 4.0);
        let flats = [[45.0, 45.0, s.low], [1.0, 1.0, top]].map(|p| face_at(&b, p));
        let by = |d| scx_local::Motion::Translate(Vec3::new(0.0, 0.0, d));
        for (lower, flat) in [(true, flats[0]), (false, flats[1])] {
            for closer in [0.4, 1.5, -0.4, -1.5] {
                let d = if lower { closer } else { -closer };
                let direct = with_cx(|cx| scx_offset::direct::move_faces(&b, &[flat], by(d), cx));
                for made in [
                    offset(&b, &[(flat, d)]),
                    direct.map(|m| (m.body, m.changes)),
                ] {
                    let case = format!("{outer} {hollow} lower {lower} by {d}");
                    if closer < 0.0 {
                        assert!(made.is_err(), "{case}");
                        continue;
                    }
                    let (made, _) = made.unwrap_or_else(|e| panic!("{case}: {e:?}"));
                    sound(&case, &made);
                    let want = volume(&s.moved(lower, d, 0.0));
                    assert!((vol(&made) - want).abs() < 1e-7, "{case}: {}", vol(&made));
                    assert_eq!(counts(&made), counts(&b), "{case}");
                }
            }
        }
    }
}

/// The foot round runs into the outer one for half its length and stands against a flat wall for the other
/// half: no one place leaves it smooth to both, so its flat does not move, by any call.
#[test]
fn a_round_that_also_rests_on_a_wall_does_not_roll() {
    let s = Shape::Step.section(6.0, 3.0, 3.0);
    // the outer round squared off beyond the middle
    let post = block([17.0, 15.0, 13.0], [3.0, 15.0, 3.0]);
    let b = union(&Shape::Step.body(&s), &post);
    let q = 3.0 * (1.0 - FRAC_1_SQRT_2);
    let low = face_at(&b, [39.0, 15.0, LOW]);
    let near = face_at(&b, [20.0 + q, 7.0, LOW + q]);
    assert_eq!(near, face_at(&b, [20.0 + q, 22.0, LOW + q]));
    for d in [-1.5, -0.4, 0.4, 1.5] {
        let case = format!("by {d}");
        for flat in [low, face_at(&b, [1.0, 15.0, LOW + 6.0])] {
            let made = offset(&b, &[(flat, d)]);
            let Err(OffsetError::Unsupported(OffsetUnsupported::Blend { why, .. })) = made else {
                panic!("{case}: {:?}", made.map(|m| vol(&m.0)));
            };
            assert_eq!(why, BlendWhy::Supports, "{case}");
        }
        let by = scx_local::Motion::Translate(Vec3::new(0.0, 0.0, d));
        let direct = with_cx(|cx| scx_offset::direct::move_faces(&b, &[low], by, cx));
        assert!(direct.is_err(), "{case}");
        let made = with_cx(|cx| scx_local::move_faces(&b, &[low], by, cx));
        let Err(LocalError::Refused(LocalRefusal::Move(MoveRefusal::TouchesBlend { faces }))) =
            made
        else {
            panic!("{case}: {made:?}");
        };
        assert_eq!(faces, [near], "{case}");
    }
}

/// `b` placed by `map`, its faces' ids kept.
fn placed(b: &Brep, map: &scx_num::math::Affine) -> Brep {
    let doc = Document::default();
    let mut draft = b.edit();
    draft.transform(map, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// The turn about (1, 2, 3) through the origin by `angle`, and then the shift by `(x, -x, x)`.
fn turn_and_shift(angle: f64, x: f64) -> scx_num::math::Affine {
    use scx_num::math::Affine;
    use scx_num::vector3d::Point3;
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), angle).unwrap();
    Affine::translation(Vec3::new(x, -x, x)) * turn
}

/// A wall exactly one resolution high is made wherever the body stands, one a hundredth lower is not and one
/// a hundredth higher is: the rounding of the coordinates it is read from is no part of its height.
#[test]
fn the_least_wall_far_from_the_origin() {
    let mut wrong = Vec::new();
    for (high, outer, hollow) in [
        (6.0, 3.0, 3.0),
        (5.0, 3.0, 3.0),
        (4.0, 1.0, 3.0),
        (3.0, 1.0, 3.0),
    ] {
        let s = Shape::Step.section(high, outer, hollow);
        let home = Shape::Step.body(&s);
        let was = Shape::Step.faces(&home, &s);
        for angle in [0.0, 0.3, 1.3] {
            for x in [0.0, 100.0, 10_000.0, 100_000.0] {
                let b = placed(&home, &turn_and_shift(angle, x));
                for lower in [true, false] {
                    for (part, more) in [(1.0, 1), (0.99, 0), (1.01, 1)] {
                        let d = outer + hollow - high + part * 1.0e-5;
                        let up = if lower { -d } else { d };
                        let case = format!("{s:?} turned {angle} shifted {x} lower {lower} {part}");
                        let made = offset(&b, &[(was[usize::from(!lower)], up)]);
                        let new = made.map(|(m, _)| counts(&m)[0] - counts(&b)[0]);
                        if !matches!(new, Ok(n) if n == more) {
                            wrong.push(format!("{case}: {new:?}"));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} {wrong:#?}", wrong.len());
}

/// How far a body is shifted along its flats, along a step's rounds or across a boss, is no part of a height
/// and says nothing about a wall: what is under one resolution is none and what is one resolution is one, both
/// sound.
#[test]
fn a_shift_along_the_flats_opens_no_short_wall() {
    use scx_num::math::Affine;
    let mut wrong = Vec::new();
    for shape in [Shape::Step, Shape::Boss, Shape::Pocket] {
        let s = shape.section(6.0, 3.0, 3.0);
        let home = shape.body(&s);
        let was = shape.faces(&home, &s);
        for y in [0.0, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9] {
            // (a circle so far off its origin is no longer round to the resolution)
            if shape != Shape::Step && y > 1e6 {
                continue;
            }
            let b = placed(&home, &Affine::translation(Vec3::new(0.0, y, 0.0)));
            for part in [0.5, 0.95, 0.99, 0.99995, 1.0, 1.01] {
                for lower in [true, false] {
                    let up = part * if lower { -1.0e-5 } else { 1.0e-5 };
                    let case = format!("{shape:?} {y} {part} lower {lower}");
                    let made = offset(&b, &[(was[usize::from(!lower)], up)]);
                    let new = made.map(|(m, _)| {
                        sound(&case, &m);
                        counts(&m)[0] - counts(&b)[0]
                    });
                    if !matches!(new, Ok(n) if n == usize::from(part >= 1.0)) {
                        wrong.push(format!("{case}: {new:?}"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} {wrong:#?}", wrong.len());
}

/// So far out along the wall that a coordinate is stored to a few hundredths of the resolution, a wall past the
/// resolution is made and a lower one is not: each move here is stored exactly. The lower flat goes by
/// Transform Face. Either flat, or both by a part each, goes by the direct move and Offset Face, which may refuse,
/// but never leave a wall out or make one too many without a word.
#[test]
fn a_wall_far_out_along_itself_is_never_lost_in_silence() {
    use scx_num::math::Affine;
    let ulp = 1.0 / f64::from(1 << 25);
    let s = Shape::Step.section(6.0, 3.0, 3.0);
    let home = Shape::Step.body(&s);
    let was = Shape::Step.faces(&home, &s);
    let (mut wrong, mut refused) = (Vec::new(), 0);
    let far = f64::from(1 << 27);
    let table = [(335, 0), (336, 1), (340, 1), (348, 1), (352, 1), (400, 1)];
    for z in [0.0, 1e8, far, -far] {
        let b = placed(&home, &Affine::translation(Vec3::new(0.0, 0.0, z)));
        for (part, more) in table {
            let d = f64::from(part) * ulp;
            let by = |d| scx_local::Motion::Translate(Vec3::new(0.0, 0.0, d));
            let new = |m: &Brep| counts(m)[0] - counts(&b)[0];
            let made = with_cx(|cx| scx_local::move_faces(&b, &[was[0]], by(-d), cx));
            match made {
                Ok(m) if new(&m.body) == more => {
                    let m = m.body;
                    for v in m
                        .face(was[0])
                        .unwrap()
                        .uses()
                        .map(|u| u.edge().geometry().ends)
                    {
                        let at = v.map(|v| m.vertex(v).unwrap().record().point.z);
                        assert_eq!(
                            at,
                            [z + LOW - d; 2],
                            "{z} {part}: the flat is where it was asked"
                        );
                    }
                    // (so far out the check may leave the short wall's own contacts undecided, but finds nothing)
                    let told =
                        with_cx(|cx| scx_check::check(&m, cx, scx_check::Scope::Full)).unwrap();
                    let bad = told.class != scx_check::Class::Solid || !told.list.is_empty();
                    if bad || !told.is_clean() && (z == 0.0 || more == 0) {
                        wrong.push(format!("{z} {part}: {told:?}"));
                    }
                    println!(
                        "{z} {part}: {more} more, undecided {}",
                        told.undecided.len()
                    );
                }
                other => wrong.push(format!("{z} {part}: {:?}", other.map(|m| new(&m.body)))),
            }
            let half = f64::from(part / 2) * ulp;
            let direct = |f, d| {
                with_cx(|cx| scx_offset::direct::move_faces(&b, &[f], by(d), cx)).map(|m| m.body)
            };
            let all = [
                ("direct lower", direct(was[0], -d)),
                ("direct upper", direct(was[1], d)),
                ("lower", offset(&b, &[(was[0], -d)]).map(|m| m.0)),
                ("upper", offset(&b, &[(was[1], d)]).map(|m| m.0)),
                (
                    "both",
                    offset(&b, &[(was[0], -half), (was[1], d - half)]).map(|m| m.0),
                ),
            ];
            for (name, made) in all {
                match made {
                    Ok(m) if new(&m) == more => {}
                    Err(e) if z != 0.0 && e.kind() != ErrorKind::Defect => refused += 1,
                    other => {
                        let other = other.map(|m| new(&m));
                        wrong.push(format!("{name} {z} {part}: {other:?}"));
                    }
                }
            }
        }
    }
    // the upper flat by Transform Face leaves its round behind: far out it does what it does at the origin
    for (part, _) in table {
        let by = scx_local::Motion::Translate(Vec3::new(0.0, 0.0, f64::from(part) * ulp));
        let new = [0.0, 1e8, far, -far].map(|z| {
            let b = placed(&home, &Affine::translation(Vec3::new(0.0, 0.0, z)));
            let made = with_cx(|cx| scx_local::move_faces(&b, &[was[1]], by, cx));
            made.map(|m| counts(&m.body))
                .map_err(|e| (e.kind(), e.to_string()))
        });
        println!("upper {part}: {new:?}");
        for made in &new[1..] {
            match (made, &new[0]) {
                (Ok(n), Ok(home)) if n == home => {}
                (Err((kind, _)), _) if *kind != ErrorKind::Defect => refused += 1,
                _ => wrong.push(format!("upper {part}: {new:?}")),
            }
        }
    }
    println!("{refused} refused");
    assert!(wrong.is_empty(), "{} {wrong:#?}", wrong.len());
}

/// The same far out and askew, where the place itself is rounded by more than a move is off the resolution: the
/// right number of faces or a refusal by name.
#[test]
fn a_wall_far_out_and_askew_is_right_or_refused() {
    let s = Shape::Step.section(6.0, 3.0, 3.0);
    let home = Shape::Step.body(&s);
    let was = Shape::Step.faces(&home, &s);
    let (mut wrong, mut refused) = (Vec::new(), 0);
    for (angle, x) in [(0.3, 5e7), (1.3, 5e7), (0.3, 1e8), (1.3, 1e8)] {
        let map = turn_and_shift(angle, x);
        let b = placed(&home, &map);
        for (d, more) in [
            (0.6e-5, 0),
            (0.9e-5, 0),
            (1.1e-5, 1),
            (1.4e-5, 1),
            (1e-3, 1),
        ] {
            let by = scx_local::Motion::Translate(map.apply_vec(Vec3::new(0.0, 0.0, -d)));
            let made = with_cx(|cx| scx_local::move_faces(&b, &[was[0]], by, cx));
            match made.map(|m| counts(&m.body)[0] - counts(&b)[0]) {
                Ok(n) if n == more => {}
                Err(e) if e.kind() != ErrorKind::Defect => refused += 1,
                other => wrong.push(format!("{angle} {x} {d}: {other:?}")),
            }
        }
    }
    println!("{refused} refused");
    assert!(wrong.is_empty(), "{} {wrong:#?}", wrong.len());
}

/// Within the rounding of the resolution a wall may be made or not, but no edge is made that is too short: each
/// height a hair apart from the next, turned and shifted askew to the step's height.
#[test]
fn a_wall_in_doubt_never_ends_in_a_defect() {
    let mut wrong = Vec::new();
    for shape in [Shape::Step, Shape::Boss, Shape::Pocket] {
        let s = shape.section(6.0, 3.0, 3.0);
        let home = shape.body(&s);
        let was = shape.faces(&home, &s);
        for angle in [0.0, 0.3, 1.3] {
            for x in [0.0, 1e4, 1e5, 1e6] {
                let b = placed(&home, &turn_and_shift(angle, x));
                for hair in 0..if shape == Shape::Step { 24 } else { 6 } {
                    let d = 1.0e-5 * (1.0 - f64::from(hair) * 1.0e-5 * (x / 1e5));
                    for lower in [true, false] {
                        let up = if lower { -d } else { d };
                        let made = offset(&b, &[(was[usize::from(!lower)], up)]);
                        let new = made.map(|(m, _)| counts(&m)[0] - counts(&b)[0]);
                        if !matches!(new, Ok(0 | 1)) || hair == 0 && !matches!(new, Ok(1)) {
                            wrong.push(format!("{shape:?} {angle} {x} {hair} {lower}: {new:?}"));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} {wrong:#?}", wrong.len());
}

/// A round picked with its flat and moved along its own axis too is where the normal move puts it: the slide
/// changes neither. Asked to go across its axis, it is refused, and not moved by the normal part alone.
#[test]
fn a_picked_round_is_not_moved_by_less_than_was_asked() {
    use scx_num::math::Affine;
    use scx_num::vector3d::Point3;
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 0.7), 0.9).unwrap();
    let mirror = Affine::reflection(Point3::ORIGIN, Vec3::new(1.0, 0.3, 0.2)).unwrap();
    let maps = [Affine::translation(Vec3::ZERO), turn, mirror, mirror * turn];
    for shape in [Shape::Step, Shape::Boss, Shape::Pocket] {
        let s = shape.section(6.0, 3.0, 3.0);
        let home = shape.body(&s);
        let was = shape.faces(&home, &s);
        for (which, map) in maps.iter().enumerate() {
            let b = placed(&home, map);
            for lower in [true, false] {
                let (flat, round) = if lower {
                    (was[0], was[2])
                } else {
                    (was[1], was[3])
                };
                let go = |picks: &[FaceId], by: Vec3| {
                    let by = scx_local::Motion::Translate(map.apply_vec(by));
                    with_cx(|cx| scx_offset::direct::move_faces(&b, picks, by, cx))
                };
                for d in [-1.0, 0.0, 1.0] {
                    let case = format!("{shape:?} map {which} lower {lower} by {d}");
                    if shape == Shape::Step {
                        for along in [-6.0, 6.0] {
                            let made = go(&[flat, round], Vec3::new(0.0, along, d));
                            let made = made.unwrap_or_else(|e| panic!("{case} along: {e:?}"));
                            sound(&case, &made.body);
                            let want = shape.volume(&s.moved(lower, d, 0.0));
                            assert!((vol(&made.body) - want).abs() < 1e-7, "{case} along");
                        }
                    }
                    for across in [-6.0, -1.0e-5, 1.0e-5, 6.0] {
                        for picks in [[flat, round], [round, flat]] {
                            let made = go(&picks, Vec3::new(across, 0.0, d));
                            let Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
                                MoveRefusal::TouchesBlend { faces },
                            )))) = made
                            else {
                                panic!("{case} across {across}: {:?}", made.map(|m| vol(&m.body)));
                            };
                            assert_eq!(faces, [round], "{case} across {across}");
                        }
                    }
                }
            }
        }
    }
}

/// A round boss on a round plate, turned in two pieces that meet in the joint, the seams of the upper one
/// `turn` round from those of the lower.
fn turned_in_two(s: &Section, turn: f64) -> Brep {
    let up = s.low + s.hollow;
    let line = |a: [f64; 2], b: [f64; 2]| Segment::line(p2(a[0], a[1]), p2(b[0], b[1]));
    let arc = |c: [f64; 2], a: [f64; 2], b: [f64; 2], sense| {
        Segment::arc(p2(c[0], c[1]), p2(a[0], a[1]), p2(b[0], b[1]), sense)
    };
    let about = |profile: Vec<Segment>, turn: f64| {
        let (sin, cos) = fmath::sin_cos(turn);
        let on = frame([0.0; 3], [sin, -cos, 0.0], [cos, sin, 0.0]);
        with_cx(|cx| {
            let region = Region::new(profile, Vec::new(), cx.doc.resolution()).unwrap();
            scx_make::revolve(&region, &on, scx_make::Turn::Full, cx)
                .unwrap()
                .body
        })
    };
    let (x, top) = (s.at_outer + s.outer, s.low + s.high);
    let lower = vec![
        line([0.0, 0.0], [28.0, 0.0]),
        line([28.0, 0.0], [28.0, s.low]),
        line([28.0, s.low], [s.at_hollow, s.low]),
        arc(
            [s.at_hollow, up],
            [s.at_hollow, s.low],
            [x, up],
            Sense::Reversed,
        ),
        line([x, up], [0.0, up]),
        line([0.0, up], [0.0, 0.0]),
    ];
    let upper = vec![
        line([0.0, up], [x, up]),
        arc([s.at_outer, up], [x, up], [s.at_outer, top], Sense::Forward),
        line([s.at_outer, top], [0.0, top]),
        line([0.0, top], [0.0, up]),
    ];
    union(&about(lower, 0.0), &about(upper, turn))
}

/// The seams of the two rounds stand at different places round the axis: moved closer the answer is the same,
/// and no wall opens where the flats part.
#[test]
fn the_two_rounds_may_have_their_seams_apart() {
    for turn in [0.375, 1.0, PI, 4.5] {
        for (outer, hollow) in [(3.0, 3.0), (2.0, 4.0)] {
            let s = Shape::Boss.section(outer + hollow, outer, hollow);
            let b = turned_in_two(&s, turn);
            let was = Shape::Boss.faces(&b, &s);
            let seams = [was[2], was[3]].map(|f| match b.face(f).unwrap().surface() {
                Surface::Torus(t) => t.frame().x().as_vec(),
                s => panic!("{s:?}"),
            });
            assert!((seams[0] - seams[1]).length() > 0.3, "{seams:?}");
            for lower in [true, false] {
                for d in [-1.5, -0.4, 0.4, 1.5] {
                    let case = format!("seams {turn} apart, {outer} {hollow} lower {lower} by {d}");
                    let made = offset(&b, &[(was[usize::from(!lower)], d)]);
                    // a wall round the axis opens at one whole circle only: the seams' ends cut the joint in
                    // two here, and the move is refused
                    if lower == (d < 0.0) {
                        let made = made.map(|m| vol(&m.0));
                        let Err(OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
                            ..
                        })) = made
                        else {
                            panic!("{case}: {made:?}");
                        };
                        continue;
                    }
                    let (made, _) = made.unwrap_or_else(|e| panic!("{case}: {e:?}"));
                    sound(&case, &made);
                    let s = s.moved(lower, d, 0.0);
                    let want = PI * 784.0 * s.low + s.over(|x| PI * x * x);
                    assert!((vol(&made) - want).abs() < 1e-7, "{case}: {}", vol(&made));
                }
            }
        }
    }
}

/// Two rounds whose axes lean from each other count as an S only where they part by no more than the
/// resolution over their whole length, however little that leans.
#[test]
fn a_long_step_whose_rounds_lean_is_judged_over_its_length() {
    let s = Shape::Step.section(6.0, 3.0, 3.0);
    let b = Shape::Step.body(&s);
    let was = Shape::Step.faces(&b, &s);
    let [_, _, near, far] = was;
    // the step is 30 long: a lean of 2e-7 is 0.6 of the resolution there, one of 5e-7 is 1.5 of it
    for (lean, is) in [(0.0, true), (2.0e-7, true), (5.0e-7, false)] {
        let mut draft = b.edit();
        let Surface::Cylinder(c) = b.face(near).unwrap().surface() else {
            panic!("a cylinder");
        };
        let f = c.frame();
        let z = f.z().as_vec() + Vec3::new(0.0, 0.0, lean);
        // about the middle of the step, so that its edges stay within the resolution of it
        let middle = (15.0 - f.origin().y) / z.y;
        let o = f.origin() - Vec3::new(0.0, 0.0, lean * middle);
        let f = scx_num::frame::Frame::new(o, z, f.x().as_vec()).unwrap();
        let leans = scx_surface::Cylinder::new(f, c.radius(), c.sense()).unwrap();
        draft.face_mut(near).unwrap().surface = Surface::Cylinder(leans);
        let b = draft.finish(&Document::default()).unwrap().0;
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        for (f, g) in [(near, far), (far, near)] {
            let meter = &mut scx_local::Meter::new(&mut budget, &stop);
            let met = scx_local::s_joint(&b, f, g, meter).unwrap();
            assert_eq!(met.is_some(), is, "{lean}");
        }
        // whichever way it goes then, no wrong body comes out
        for lower in [true, false] {
            for d in [-1.5, -0.4, 0.4, 1.5] {
                let case = format!("lean {lean} lower {lower} by {d}");
                let made = offset(&b, &[(was[usize::from(!lower)], d)]);
                // (a round that leans is refused before the S is looked at: it is not tangent closely enough)
                assert!(made.is_ok() || lean > 0.0, "{case}: {:?}", made.map(|_| ()));
                if let Ok((made, _)) = made {
                    sound(&case, &made);
                    let want = Shape::Step.volume(&s.moved(lower, d, 0.0));
                    // (a layer of the resolution on the round is about 1.4e-3)
                    assert!((vol(&made) - want).abs() < 1e-2, "{case}: {}", vol(&made));
                }
            }
        }
    }
}

/// The outer round cut off before it comes level: the hollow one rolls up to the cut, and past it the
/// refusal says so, where flats that close up on the rounds use the radius up.
#[test]
fn past_an_end_is_told_from_used_up() {
    let s = Shape::Step.section(6.0, 3.0, 3.0);
    let whole = Shape::Step.body(&s);
    let b = cut(&whole, &block([-1.0, -1.0, 14.5], [50.0, 40.0, 10.0]));
    let low = face_at(&b, [39.0, 15.0, LOW]);
    let (made, _) = offset(&b, &[(low, 2.0)]).unwrap();
    sound("up to the cut", &made);
    let why = |b: &Brep, f: FaceId, d: f64| match offset(b, &[(f, d)]) {
        Err(OffsetError::Unsupported(OffsetUnsupported::Blend { why, .. })) => why,
        other => panic!("{:?}", other.map(|m| vol(&m.0))),
    };
    assert_eq!(why(&b, low, 3.5), BlendWhy::PastEnd);
    let low = face_at(&whole, [39.0, 15.0, LOW]);
    assert_eq!(why(&whole, low, 6.0), BlendWhy::Size);
}

/// Both flats and both rounds of a step moved across together: whatever comes out, it is not the step where
/// it was.
#[test]
fn a_whole_step_asked_across_goes_there_or_nowhere() {
    let s = Shape::Step.section(6.0, 3.0, 3.0);
    let b = Shape::Step.body(&s);
    let was = Shape::Step.faces(&b, &s);
    for across in [-6.0, 6.0] {
        let by = scx_local::Motion::Translate(Vec3::new(across, 0.0, 0.0));
        let made = with_cx(|cx| scx_offset::direct::move_faces(&b, &was, by, cx));
        if let Ok(made) = made {
            sound("across", &made.body);
            assert!((vol(&made.body) - vol(&b) - 180.0 * across).abs() < 1e-7);
        }
    }
}

/// `b` with each of its regions of material made empty, or each empty one it encloses made material.
fn with_material(b: &Brep, solid: bool) -> Brep {
    let doc = Document::default();
    let mut draft = b.edit();
    for r in b.regions().filter(|r| r.id() != RegionId::OUTSIDE) {
        draft.region_mut(r.id()).unwrap().solid = solid;
    }
    draft.finish(&doc).unwrap().0
}

/// A closed sheet that records what it encloses: a flat dragged, or put across by Transform Face, goes as the
/// solid's does and leaves a sheet, on the rounds' own surfaces and on spline copies.
#[test]
fn a_closed_sheet_moves_as_its_solid() {
    let by = |d| scx_local::Motion::Translate(Vec3::new(0.0, 0.0, d));
    for shape in [Shape::Step, Shape::Boss, Shape::Pocket] {
        let s = shape.section(6.0, 3.0, 3.0);
        let plain = shape.body(&s);
        let was = shape.faces(&plain, &s);
        for b in [plain.clone(), on_nets(&plain, &was[2..4])] {
            let sheet = with_material(&b, false);
            for (lower, d) in [(true, -1.5), (true, 1.5), (false, -1.5), (false, 1.5)] {
                let flat = was[usize::from(!lower)];
                let mut all = vec![(
                    "direct",
                    with_cx(|cx| scx_offset::direct::move_faces(&sheet, &[flat], by(d), cx)),
                )];
                if lower {
                    let made = with_cx(|cx| scx_local::move_faces(&sheet, &[flat], by(d), cx));
                    all.push(("transform", made.map_err(OffsetError::Local)));
                }
                for (name, made) in all {
                    let case = format!("{shape:?} {name} lower {lower} by {d}");
                    let made = made.map(|m| {
                        assert!(m.body.regions().all(|r| !r.is_solid()), "{case}");
                        (with_material(&m.body, true), m.changes)
                    });
                    is(
                        &case,
                        shape,
                        (was, counts(&b)[0]),
                        made,
                        &s.moved(lower, d, 0.0),
                    );
                }
            }
        }
    }
}

/// A post whose wall is one closed spline stands on the lower flat with a round at its foot. The rounds of the
/// S on spline copies have the whole body read, and the post's wall is near a cylinder or is none: its foot
/// goes with the flat either way.
#[test]
fn a_spline_post_beside_an_s_goes_with_the_flat() {
    let s = Shape::Step.section(6.0, 3.0, 3.0);
    let plain = Shape::Step.body(&s);
    let was = Shape::Step.faces(&plain, &s);
    for lobes in [0.0, 0.3] {
        let points: Vec<_> = (0..=36)
            .map(|k| {
                let a = f64::from(k % 36 * 10).to_radians();
                let (r, (sin, cos)) = (3.0 + lobes * fmath::cos(3.0 * a), fmath::sin_cos(a));
                p2(r * cos, r * sin)
            })
            .collect();
        let outline: Vec<Segment> = fit_beziers(&points, Closure::Closed)
            .unwrap()
            .iter()
            .map(|&[a, b, c, d]| Segment::cubic(a, b, c, d))
            .collect();
        let joins = vec![vec![true; outline.len()]];
        let on = frame([32.0, 15.0, 5.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let post = with_cx(|cx| {
            let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
            let span = scx_make::Span::new(mm(0.0), mm(15.0));
            scx_make::extrude_joined(&region, &joins, &on, span, cx)
                .unwrap()
                .body
        });
        let area = vol(&post) / 15.0;
        let b = fillet(&union(&plain, &post), &[[35.0 + lobes, 15.0, LOW]], 1.0);
        let start = vol(&b);
        for (name, b) in [("plain", b.clone()), ("nets", on_nets(&b, &was[2..4]))] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for d in [-1.5, -0.4, 0.4, 1.5] {
                    let case = format!("lobes {lobes} {name} {proofs:?} by {d}");
                    let doc = Document::default();
                    let settings = Settings::new().with_proofs(proofs);
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let asks = [(was[0], mm(d))];
                    let made = scx_offset::offset_faces(&b, &asks, Join::Extend, &mut cx)
                        .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                        .body;
                    sound(&case, &made);
                    let step = Shape::Step.volume(&s.moved(true, d, 0.0)) - Shape::Step.volume(&s);
                    let want = start + step - area * d;
                    assert!(
                        (vol(&made) - want).abs() < 1e-5,
                        "{case}: {} for {want}",
                        vol(&made)
                    );
                }
            }
        }
    }
}
