// Written for solidcorex. Apache-2.0.
//! `pick` (ray) beside the ray's start: the ray is a half-line, so what lies behind its start is
//! as far from it as from the start itself, and an edge, a face or a vertex is a hit where that
//! distance is within the aperture and nowhere else. Judged against distances sampled along each
//! edge and along the ray, whose steps bound what they can miss.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use crate::common;

use scx_bodyq::{BodyqError, BodyqUnsupported, RayPicked, pick, pick_at};
use scx_brep::{Brep, Document, Edge, EdgeShape, Entity, EntityKind};
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::fmath::{self, hypot};
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_testkit::bodies::made::wire;

/// More than any coincidence of these bodies.
const CLEAR: f64 = 1e-4;

fn ray(b: &Brep, o: Point3, d: Vec3, want: EntityKind, a: f64) -> Vec<RayPicked> {
    let (mut w, stop) = (Budget::unlimited(), Stop::new());
    pick(b, o, d, want, Length::from_mm(a), &mut w, &stop).unwrap()
}

/// What a ray up from the origin picks of the one edge `curve` over `[from, to]`.
fn up(curve: &Curve, [from, to]: [f64; 2], aperture: f64) -> Vec<RayPicked> {
    let over = Extent1d::new(from, to).unwrap();
    let body = wire(curve, over, &Document::default()).unwrap();
    ray(&body, Point3::ORIGIN, Vec3::Z, EntityKind::Edge, aperture)
}

/// A circle in the plane y = 0 about `(0, 0, z)`, its parameter from its lowest place.
fn hoop(z: f64, radius: f64) -> Curve {
    let f = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Y, -Vec3::Z).unwrap();
    Curve::Circle(Circle::new(f, Length::from_mm(radius), Sense::Forward).unwrap())
}

/// The distance from `q` to the ray from `o` along the unit `d`.
fn off(o: Point3, d: Vec3, q: Point3) -> f64 {
    let w = q - o;
    (w - d * w.dot(d).max(0.0)).length()
}

/// An edge that comes within the aperture from behind the start and goes back there, never as far
/// from the ray's own line as the aperture: circles narrower than it, their ends out of its reach.
#[test]
fn an_edge_that_comes_from_behind_the_start_and_goes_back_is_picked_there() {
    for radius in [0.2, 0.5, 0.9, 0.99, 1.0, 1.3, 7.0] {
        for (gap, hit) in [(0.3, true), (0.95, true), (1.05, false)] {
            let whole = [0.0, core::f64::consts::TAU];
            let hits = up(&hoop(-gap - radius, radius), whole, 1.0);
            assert_eq!(hits.len(), usize::from(hit), "{radius} {gap}: {hits:?}");
            for h in hits {
                assert_eq!(h.depth, 0.0);
                assert!((h.distance - gap).abs() < 1e-9, "{radius}: {h:?}");
            }
        }
    }
}

/// The polyline through `at` in the plane y = 0, each its x and z, a unit of the parameter apart.
fn zigzag(at: &[[f64; 2]]) -> (Curve, [f64; 2]) {
    #[allow(clippy::cast_precision_loss)]
    let mut knots: Vec<f64> = (0..at.len()).map(|k| k as f64).collect();
    let last = knots[knots.len() - 1];
    knots.insert(0, 0.0);
    knots.push(last);
    let points = at.iter().map(|&[x, z]| [x, 0.0, z]).collect();
    let knots = KnotVector::new(1, knots).unwrap();
    let curve = NurbsCurve::new(knots, points, None).unwrap();
    (Curve::Nurbs(curve.into()), [0.0, last])
}

/// What a ray up from the origin picks of the polyline through `at` at aperture 1, run either way:
/// one hit for each connected stretch within it, at each of `places` (x, z).
#[track_caller]
fn picked_of(at: &[[f64; 2]], places: &[[f64; 2]]) {
    let back: Vec<_> = at.iter().rev().copied().collect();
    for at in [at.to_vec(), back] {
        let (curve, over) = zigzag(&at);
        let mut hits = up(&curve, over, 1.0);
        assert_eq!(hits.len(), places.len(), "{hits:?}");
        hits.sort_by(|a, b| a.at.x.total_cmp(&b.at.x));
        for (h, &[x, z]) in hits.iter().zip(places) {
            assert!(h.at.distance(Point3::new(x, 0.0, z)) < 1e-6, "{h:?}");
            assert!((h.distance - hypot(x, z.min(0.0))).abs() < 1e-9, "{h:?}");
            assert!((h.depth - z.max(0.0)).abs() < 1e-6, "{h:?}");
        }
    }
}

/// Behind the start the aperture ends at the sphere about it: a wire that comes in there once has
/// one place however often it turns inside, and one that comes in three times has three.
#[test]
fn a_wire_behind_the_start_is_picked_once_for_each_time_it_comes_within() {
    let once = [
        [0.1, -1.5],
        [0.2, -0.4],
        [0.3, -0.6],
        [0.4, -0.3],
        [0.5, -0.25],
    ];
    picked_of(&once, &[[0.2, -0.4]]);
    let low = [0.1, 0.3, 0.5, 0.7].map(|x| [x, -1.5]);
    let high = [0.2, 0.4, 0.6].map(|x| [x, -0.3]);
    let thrice = [low[0], high[0], low[1], high[1], low[2], high[2], low[3]];
    picked_of(&thrice, &high);
}

/// A wire that comes in beside the ray, turns twice there and goes out behind the start is one
/// stretch, nearest at its turn before the start; it comes in behind the start once more.
#[test]
fn a_stretch_goes_on_from_beside_the_ray_to_behind_its_start() {
    let first = [[2.0, 3.0], [0.3, 2.0], [0.6, 1.0], [0.5, -0.2], [2.0, -0.4]];
    picked_of(&first, &[[0.3, 2.0]]);
    let again = [first.as_slice(), &[[2.0, -3.0], [0.4, -0.8], [2.0, -3.5]]].concat();
    picked_of(&again, &[[0.3, 2.0], [0.4, -0.8]]);
}

/// An edge known only to 0.001 is picked with no aperture where it comes that near the start from
/// behind, though both its ends are farther and it leaves again before it meets the tube: a straight
/// wire across the ray, run either way. The aperture of nothing and next to nothing are alike.
#[test]
fn an_edge_behind_the_start_is_picked_within_its_own_record() {
    const R: f64 = 0.001;
    let of = |z: f64, side: f64, aperture: f64| {
        let (curve, [from, to]) = zigzag(&[[-0.75 * R * side, z * R], [0.75 * R * side, z * R]]);
        let body = wire(
            &curve,
            Extent1d::new(from, to).unwrap(),
            &Document::default(),
        )
        .unwrap();
        let id = body.edges().next().unwrap().id();
        let mut d = body.edit();
        d.edge_mut(id).unwrap().accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(R)).unwrap(),
            basis: Basis::Measured,
        }));
        let (body, _) = d.finish(&Document::default()).map_err(|u| u.cause).unwrap();
        ray(&body, Point3::ORIGIN, Vec3::Z, EntityKind::Edge, aperture)
    };
    for side in [1.0, -1.0] {
        for aperture in [0.0, 1e-9] {
            let hits = of(-0.8, side, aperture);
            assert_eq!(hits.len(), 1, "{side} {aperture}: {hits:?}");
            assert_eq!(hits[0].depth, 0.0);
            assert!((hits[0].distance - 0.8 * R).abs() < 1e-9, "{hits:?}");
            assert!(hits[0].at.distance(Point3::new(0.0, 0.0, -0.8 * R)) < 1e-6);
            assert_eq!(of(-1.2, side, aperture), [], "{side} {aperture}");
        }
    }
}

/// A closed edge whose own start lies within the aperture is one stretch across it.
#[test]
fn a_closed_edge_that_starts_within_the_aperture_is_picked_once() {
    let turn = 0.2_f64;
    let x = Vec3::new(fmath::sin(turn), 0.0, fmath::cos(turn));
    let f = Frame::new(Point3::new(0.0, 0.0, -1.3), Vec3::Y, x).unwrap();
    let c = Circle::new(f, Length::from_mm(1.0), Sense::Forward).unwrap();
    let hits = up(&Curve::Circle(c), [0.0, core::f64::consts::TAU], 1.0);
    assert_eq!(hits.len(), 1, "{hits:?}");
    assert!((hits[0].distance - 0.3).abs() < 1e-9, "{hits:?}");
}

/// What turns about the ray's line far behind its start costs the meeting with the tube alone, four
/// units a turn, and no search: a wire with one end near the start, and as many turns across the
/// line 20 behind it as asked. Searched for a least at each it was six.
#[test]
fn turns_far_behind_the_start_are_not_searched() {
    let work = |turns: i32| {
        let mut at = vec![[0.5, -0.2], [0.5, -20.0]];
        at.extend((0..turns).map(|k| {
            let x = if k % 2 == 0 { 2.0 } else { -2.0 };
            [x, -20.0 - 0.01 * f64::from(k)]
        }));
        let (curve, [from, to]) = zigzag(&at);
        let over = Extent1d::new(from, to).unwrap();
        let body = wire(&curve, over, &Document::default()).unwrap();
        let (mut w, stop) = (Budget::unlimited(), Stop::new());
        let a = Length::from_mm(1.0);
        let hits = pick(
            &body,
            Point3::ORIGIN,
            Vec3::Z,
            EntityKind::Edge,
            a,
            &mut w,
            &stop,
        );
        let hits = hits.unwrap();
        assert_eq!(hits.len(), 1, "{hits:?}");
        assert!((hits[0].distance - hypot(0.5, 0.2)).abs() < 1e-9);
        w.used()
    };
    let (few, many) = (work(100), work(3200));
    assert!(many - few < 5 * 3100, "{few} {many}");
}

/// The least distance from the ray to `edge` lies in the range given: the least of its distances
/// at places along it, less half the step between two. With it, how many connected stretches of
/// those places lie within each of three apertures, the ends of a closed edge one place.
fn to_edge(edge: Edge<'_>, o: Point3, d: Vec3, a: [f64; 3]) -> Option<([f64; 2], [usize; 3])> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let at = |k: u32| {
        let f = f64::from(k) / 4000.0;
        curve.point(interval.min() + f * (interval.max() - interval.min()))
    };
    let places: Vec<Point3> = (0..=4000).map(at).collect();
    let step = places.windows(2).map(|w| w[0].distance(w[1]));
    let step = step.fold(0.0, f64::max);
    let least = places.iter().map(|&q| off(o, d, q));
    let least = least.fold(f64::INFINITY, f64::min);
    // An arc is a little longer than its chord.
    let closed = places[0].distance(places[4000]) < 1e-9;
    let stretches = a.map(|a| {
        let within: Vec<bool> = places.iter().map(|&q| off(o, d, q) < a).collect();
        let comes_in = within.windows(2).filter(|w| !w[0] && w[1]).count();
        // A closed edge that is within at its ends comes in there from its other end.
        let starts = within[0] && !(closed && comes_in > 0);
        comes_in + usize::from(starts)
    });
    Some(([least - 0.51 * step, least], stretches))
}

/// Numbers in [-1, 1) that are the same on every run.
struct Draws(u64);

impl Draws {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        #[allow(clippy::cast_precision_loss)]
        let unit = ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 52) as f64;
        unit - 1.0
    }

    fn vector(&mut self) -> Vec3 {
        Vec3::new(self.next(), self.next(), self.next())
    }
}

/// The one primitive called `name`, or its NURBS twin.
fn primitive(name: &str, twin: bool) -> Brep {
    let mut all = common::primitives().into_iter();
    let (_, body, _) = all.find(|p| p.0 == name).unwrap();
    if twin {
        common::nurbs_twin(&body)
    } else {
        body
    }
}

/// Every primitive in every frame, and its NURBS twin.
fn bodies() -> Vec<(String, Brep)> {
    let all = common::primitives().into_iter();
    all.flat_map(|(name, body, _)| {
        let twin = common::nurbs_twin(&body);
        [(format!("{name}, NURBS"), twin), (name, body)]
    })
    .collect()
}

/// Rays that start near an edge of `body`, any way they point, each with an aperture.
fn starts(body: &Brep, draws: &mut Draws, each: usize) -> Vec<(Point3, Vec3, f64)> {
    let mut out = Vec::new();
    for edge in body.edges() {
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        for _ in 0..each {
            let f = 0.5 + 0.5 * draws.next();
            let q = curve.point(interval.min() + f * (interval.max() - interval.min()));
            let o = q + draws.vector() * 1.2;
            let d = draws.vector();
            out.push((o, d * (1.0 / d.length()), 1.0 + draws.next()));
        }
    }
    out
}

#[test]
fn the_edges_picked_are_those_within_the_aperture_of_the_half_line() {
    let mut draws = Draws(1);
    let (mut held, mut out, mut several, mut wrong) = (0, 0, 0, Vec::new());
    for (name, body) in bodies() {
        for (o, d, a) in starts(&body, &mut draws, 60) {
            let hits = ray(&body, o, d, EntityKind::Edge, a);
            for edge in body.edges() {
                let about = [a - 0.005, a, a + 0.005];
                let Some(([low, high], [less, count, more])) = to_edge(edge, o, d, about) else {
                    continue;
                };
                let of = hits.iter().filter(|h| h.entity == Entity::Edge(edge.id()));
                let got = of.clone().next().is_some();
                // Judged where a little more or less aperture makes no other count.
                if less == count && count == more {
                    let n = of.count();
                    if n != count {
                        wrong.push(format!(
                            "{name}: {n} hits, {count} stretches, {a}: {o:?} {d:?}"
                        ));
                    }
                    several += usize::from(count > 1);
                }
                if high < a && !got {
                    wrong.push(format!("{name}: missed at {high}, {a}: {o:?} {d:?}"));
                } else if low > a + CLEAR && got {
                    wrong.push(format!("{name}: picked at {low}, {a}: {o:?} {d:?}"));
                }
                held += usize::from(high < a);
                out += usize::from(low > a + CLEAR);
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} {:#?}",
        wrong.len(),
        &wrong[..wrong.len().min(12)]
    );
    assert!(held > 1000 && out > 1000, "{held} {out}");
    assert!(several > 20, "{several}");
}

/// The faces by their distances from places along the ray ([`pick_at`]), a step apart.
#[test]
fn the_faces_picked_are_those_within_the_aperture_of_the_half_line() {
    const STEP: f64 = 0.05;
    let mut draws = Draws(2);
    let (mut held, mut out, mut wrong) = (0, 0, Vec::new());
    let (mut asked, mut undecided) = (0, Vec::new());
    for (name, body) in bodies() {
        for (o, d, a) in starts(&body, &mut draws, 4) {
            let (mut w, stop) = (Budget::unlimited(), Stop::new());
            let hits = pick(
                &body,
                o,
                d,
                EntityKind::Face,
                Length::from_mm(a),
                &mut w,
                &stop,
            );
            let hits = match hits {
                Ok(hits) => hits,
                // A box the certified search of a NURBS face cannot prove is refused by name.
                Err(BodyqError::Unsupported(BodyqUnsupported::RayUndecided { at }))
                    if name.ends_with("NURBS") =>
                {
                    undecided.push(format!("{name}: {at:?}: {o:?} {d:?}, {a}"));
                    continue;
                }
                Err(e) => panic!("{name}: {e:?}: {o:?} {d:?}, {a}"),
            };
            asked += 1;
            let places: Vec<Point3> = (0..300).map(|k| o + d * (STEP * f64::from(k))).collect();
            let far = Length::from_mm(100.0);
            let (mut w, stop) = (Budget::unlimited(), Stop::new());
            let rows = pick_at(&body, &places, EntityKind::Face, far, &mut w, &stop).unwrap();
            for face in body.faces() {
                let id = Entity::Face(face.id());
                let high = rows.iter().flatten().filter(|h| h.entity == id);
                let high = high.map(|h| h.distance).fold(f64::INFINITY, f64::min);
                let low = high - 0.5 * STEP;
                let got = hits.iter().any(|h| h.entity == id);
                if high < a && !got {
                    wrong.push(format!("{name}: missed at {high}, {a}: {o:?} {d:?}"));
                } else if low > a + CLEAR && got {
                    wrong.push(format!("{name}: picked at {low}, {a}: {o:?} {d:?}"));
                }
                held += usize::from(high < a);
                out += usize::from(low > a + CLEAR);
            }
        }
    }
    // One ray in seven is not decided at a NURBS face, the same ones as before the ray's start was
    // looked at.
    assert!(undecided.len() * 6 < asked, "{asked} {undecided:#?}");
    assert!(
        wrong.is_empty(),
        "{} {:#?}",
        wrong.len(),
        &wrong[..wrong.len().min(12)]
    );
    assert!(held > 100 && out > 100, "{held} {out}");
}

/// The face `which` of `body` is within the aperture `a` of the ray's start but nearer to the ray
/// further along, at an edge: the nearer place is picked, not the start.
fn picked_past_its_start(body: &Brep, which: usize, (o, d): ([f64; 3], [f64; 3]), a: f64) {
    const STEP: f64 = 0.001;
    let (o, d) = (Point3::new(o[0], o[1], o[2]), Vec3::new(d[0], d[1], d[2]));
    let face = Entity::Face(body.faces().nth(which).unwrap().id());
    let along: Vec<Point3> = (0..2000).map(|k| o + d * (STEP * f64::from(k))).collect();
    let (mut w, stop) = (Budget::unlimited(), Stop::new());
    let far = Length::from_mm(10.0);
    let rows = pick_at(body, &along, EntityKind::Face, far, &mut w, &stop).unwrap();
    let far_off: Vec<f64> = rows
        .iter()
        .map(|row| row.iter().find(|h| h.entity == face).unwrap().distance)
        .collect();
    let least = far_off.iter().copied().fold(f64::INFINITY, f64::min);
    assert!(least + 0.02 < far_off[0] && far_off[0] < a, "{least}");
    let hits = ray(body, o, d, EntityKind::Face, a);
    let hit = hits.iter().find(|h| h.entity == face).unwrap();
    assert!(hit.distance < least + CLEAR, "{least} {hit:?}");
    assert!(hit.distance > least - STEP, "{least} {hit:?}");
}

/// The aperture is wider than the torus's tube can grow, so no offset surface says where the ray
/// dips toward it.
#[test]
fn a_torus_is_not_picked_at_the_start_where_its_edge_is_nearer() {
    picked_past_its_start(
        &primitive("torus turned", false),
        0,
        (
            [
                4.791_035_452_527_568,
                -0.987_412_782_929_838_3,
                -0.589_914_006_754_866_7,
            ],
            [
                -0.881_085_654_569_415_3,
                0.217_271_956_274_515_18,
                0.420_096_377_428_596_9,
            ],
        ),
        1.999_61,
    );
}

#[test]
fn a_nurbs_face_is_not_picked_at_the_start_where_its_edge_is_nearer() {
    picked_past_its_start(
        &primitive("cylinder turned", true),
        1,
        (
            [
                2.850_620_838_929_973_6,
                -3.364_835_607_852_125_3,
                3.191_337_915_512_543,
            ],
            [
                -0.704_310_572_856_786,
                0.683_142_591_413_108_1,
                -0.193_035_791_395_090_92,
            ],
        ),
        1.800_62,
    );
    picked_past_its_start(
        &primitive("block turned", true),
        1,
        (
            [
                6.817_811_814_557_283,
                -3.543_727_193_965_330_5,
                1.870_672_401_499_050_6,
            ],
            [
                -0.971_235_808_615_509_8,
                -0.228_157_472_192_215_47,
                0.068_155_498_280_293_55,
            ],
        ),
        1.531_62,
    );
}
