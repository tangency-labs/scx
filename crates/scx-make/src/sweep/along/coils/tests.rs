// Written for solidcorex. Apache-2.0.
//! The coil rule against the sweep's own placements ([`placement_at`]): a place it finds lies in
//! both sections, and a dense walk finds none it missed.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::Document;
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_planar::loop_winding;

use super::*;
use crate::frames::{Stop, frames};
use crate::sweep::walls::farthest;
use crate::sweep::{Placement, Shape, placement_at};

const ZONE: f64 = 1e-5;

fn at(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn polygon(p: &[(f64, f64)]) -> Vec<Segment> {
    (0..p.len())
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            Segment::line(at(a.0, a.1), at(b.0, b.1))
        })
        .collect()
}

/// The rule's own search along the helix of rise `b`, and what it charged.
fn searched(c: &Coils<'_>, b: f64) -> (Option<Crossing>, u64) {
    let (mut budget, stop) = (Budget::unlimited(), scx_num::budget::Stop::new());
    let found = c.meet(b, DEEP * ZONE, &mut Spend::new(&mut budget, &stop));
    (found.unwrap(), budget.used())
}

fn disc(x: f64, y: f64, r: f64) -> Vec<Segment> {
    vec![Segment::circle(at(x, y), r, Sense::Forward)]
}

/// A path that starts with a line of length `lead` (none at 0) into a helix about an axis that
/// is none of the world's, its pitch of either sign.
struct Case {
    path: Path,
    plane: Frame,
    shape: Shape,
    helix: usize,
}

impl Case {
    fn new((a, pitch, turns): (f64, f64, f64), lead: f64, shape: Shape) -> Self {
        let axis = Vec3::new(1.0, 2.0, 2.0).normalized().unwrap();
        let out = Vec3::new(2.0, 1.0, -2.0).normalized().unwrap().as_vec();
        let (k, centre) = (axis.as_vec(), Point3::new(3.0, -4.0, 5.0));
        let start = centre + out * a;
        let rise = pitch / TAU;
        let t = (k.cross(out) * a + k * rise).normalized().unwrap().as_vec();
        let helix = Piece::Helix {
            centre,
            axis,
            start,
            angle: turns * TAU,
            rise,
        };
        let from = start - t * lead;
        let mut pieces = vec![helix];
        if lead > 0.0 {
            pieces.insert(0, Piece::Line { from, to: start });
        }
        Self {
            path: Path::new(&pieces, Document::default().resolution()).unwrap(),
            plane: Frame::new(from, t, out * 0.8 + k * 0.6).unwrap(),
            shape,
            helix: pieces.len() - 1,
        }
    }

    fn lift(&self, q: Point2) -> Point3 {
        let f = &self.plane;
        f.origin() + f.x().as_vec() * q.x + f.y().as_vec() * q.y
    }

    /// The sweep's own placement at the fraction `f`, and the tangent there.
    fn place(&self, f: f64) -> (Placement, Vec3) {
        let s = frames(&self.path, &[Stop::At(0.0), Stop::At(f)]).unwrap();
        let start = (s[0].at, s[0].tangent);
        let p = placement_at(&s[1], self.plane.z(), &self.shape, start, f).unwrap();
        (p, s[1].tangent.as_vec())
    }

    /// The fraction of the path at the turn `phi` of the helix.
    fn fraction(&self, phi: f64) -> f64 {
        let (piece, f0, _) = self.path.joints().nth(self.helix).unwrap();
        let Piece::Helix { angle, .. } = *piece else {
            panic!("a helix");
        };
        f0 + (1.0 - f0) * phi / angle
    }

    /// The profile as the sweep hands it to the rule, `lift` its way into space.
    fn carried<T>(
        &self,
        outline: &[Segment],
        lift: &dyn Fn(Point2) -> Point3,
        f: impl FnOnce(&Carriage<'_>) -> T,
    ) -> T {
        let ends: Vec<f64> = self.path.joints().map(|(_, f, _)| f).chain([1.0]).collect();
        let placed: Vec<Placement> = ends.iter().map(|&f| self.place(f).0).collect();
        f(&Carriage {
            shape: self.shape,
            outer: outline,
            lift,
            stations: (&ends, &placed),
            every: farthest(outline) * self.shape.end_scale.max(1.0),
            zone: ZONE,
        })
    }

    fn read<T>(&self, outline: &[Segment], f: impl FnOnce(&Run, &Coils<'_>) -> T) -> T {
        self.carried(outline, &|q| self.lift(q), |carried| {
            let (mut budget, stop) = (Budget::unlimited(), scx_num::budget::Stop::new());
            let mut spend = Spend::new(&mut budget, &stop);
            let run = runs(&self.path, 1e-8, &mut spend).unwrap()[0];
            let read = Outline::new(outline, &mut spend).unwrap().unwrap();
            f(&run, &Coils::new(&run, carried, &read).unwrap())
        })
    }

    /// `turns` turns of one helix, a line on from its end, and so on: `count` helices.
    fn chain(count: usize, (a, pitch, turns): (f64, f64, f64)) -> Self {
        let b = pitch / TAU;
        let mut pieces = Vec::new();
        let (mut foot, mut from) = (Point3::ORIGIN, 0.0);
        for i in 0..count {
            let out = |t: f64| Vec3::new(fmath::cos(t), fmath::sin(t), 0.0);
            pieces.push(Piece::Helix {
                centre: foot,
                axis: UnitVec3::Z,
                start: foot + out(from) * a,
                angle: turns * TAU,
                rise: b,
            });
            from += turns * TAU;
            foot += Vec3::Z * (b * turns * TAU);
            if i + 1 < count {
                let t = Vec3::new(-fmath::sin(from) * a, fmath::cos(from) * a, b);
                let at = foot + out(from) * a;
                pieces.push(Piece::Line {
                    from: at,
                    to: at + t,
                });
                foot += t;
            }
        }
        let t = Vec3::new(0.0, a, b);
        Self {
            path: Path::new(&pieces, Document::default().resolution()).unwrap(),
            plane: Frame::new(Point3::new(a, 0.0, 0.0), t, Vec3::X).unwrap(),
            shape: Shape::PLAIN,
            helix: 0,
        }
    }

    /// How deep `x` lies in the profile's section at the turn `phi` (below nothing outside), and
    /// how far off its plane.
    fn depth(&self, outline: &[Segment], phi: f64, x: Point3) -> (f64, f64) {
        let (p, t) = self.place(self.fraction(phi));
        let (o, ex, ey) = (
            p.place(self.lift(at(0.0, 0.0))),
            p.apply(self.plane.x().as_vec()),
            p.apply(self.plane.y().as_vec()),
        );
        let w = x - o;
        let size = ex.length();
        let q = at(w.dot(ex) / (size * size), w.dot(ey) / (size * size));
        let near = outline
            .iter()
            .map(|s| s.distance_to(q).unwrap())
            .fold(f64::INFINITY, f64::min);
        let sign = if loop_winding(outline, q) == Some(0) {
            -1.0
        } else {
            1.0
        };
        (sign * near * size, w.dot(t))
    }

    /// How far off the section plane at the turn `phi` the place `x` lies.
    fn off(&self, phi: f64, x: Point3) -> f64 {
        let s = frames(&self.path, &[Stop::At(self.fraction(phi))]).unwrap();
        (x - s[0].at).dot(s[0].tangent.as_vec())
    }
}

fn laws(k: UnitVec3) -> Vec<(&'static str, Shape)> {
    let upright = |along| Orientation::Direction {
        along,
        least_sine: 1e-3,
    };
    let leaning = (k.as_vec() + Vec3::new(0.3, 0.0, 0.1))
        .normalized()
        .unwrap();
    let plain = Shape::PLAIN;
    vec![
        ("plain", plain),
        (
            "twisted",
            Shape {
                twist: 2.5,
                ..plain
            },
        ),
        (
            "growing",
            Shape {
                end_scale: 1.3,
                ..plain
            },
        ),
        (
            "upright",
            Shape {
                orientation: upright(k),
                ..plain
            },
        ),
        (
            "upright to a leaning direction, twisted and shrinking",
            Shape {
                orientation: upright(leaning),
                twist: -1.0,
                end_scale: 0.8,
            },
        ),
    ]
}

/// Every law, profile and hand at pitches from far too small to ample: a place found is one point
/// of space on the outline of the first section and more than two zones inside the second, both in
/// the helix's turns; and where none is found, no point of a dense walk over the outline lies
/// deeper than a hundredth in a later section.
#[test]
fn a_place_found_is_in_both_sections_and_none_is_missed() {
    let axis = Vec3::new(1.0, 2.0, 2.0).normalized().unwrap();
    let ell = polygon(&[
        (-1.5, -1.0),
        (1.5, -1.0),
        (1.5, 0.0),
        (-0.5, 0.0),
        (-0.5, 1.2),
        (-1.5, 1.2),
    ]);
    let bar = polygon(&[(-2.0, -0.7), (2.0, -0.7), (2.0, 0.7), (-2.0, 0.7)]);
    let profiles = [
        ("disc", disc(0.0, 0.0, 1.5)),
        ("disc beside the path", disc(1.0, 0.8, 1.2)),
        ("bar", bar),
        ("ell", ell),
    ];
    let turns = 2.3;
    let (mut met, mut clear) = (0, 0);
    for (law, shape) in laws(axis) {
        for (profile, outline) in &profiles {
            for (pitch, lead) in [(1.2, 0.0), (-2.6, 7.0), (3.1, 0.0), (-3.9, 0.0), (5.6, 7.0)] {
                let what = format!("{law} {profile} at {pitch}");
                let case = Case::new((8.0, pitch, turns), lead, shape);
                let found = case.read(outline, |run, c| searched(c, run.rise).0);
                if let Some(s) = found {
                    met += 1;
                    let [a, b] = s.phi;
                    assert!(a >= 0.0 && a < b && b <= turns * TAU, "{what}: {s:?}");
                    let put =
                        |phi: f64, q: Point2| case.place(case.fraction(phi)).0.place(case.lift(q));
                    let (x, y) = (put(a, s.drawn[0]), put(b, s.drawn[1]));
                    assert!(x.distance(y) < 1e-9, "{what}: {x:?} {y:?}");
                    let (on, off) = case.depth(outline, a, x);
                    assert!(on.abs() < 1e-9 && off.abs() < 1e-9, "{what}: {on} {off}");
                    let (deep, off) = case.depth(outline, b, x);
                    assert!(deep > 2.0 * ZONE && off.abs() < 1e-9, "{what}: {deep}");
                    continue;
                }
                clear += 1;
                for i in 0..24 {
                    let phi = 1.3 * TAU * f64::from(i) / 24.0;
                    let (p, _) = case.place(case.fraction(phi));
                    for j in 0..40 * outline.len() {
                        let q = outline[j / 40].point_at((j % 40) as f64 / 40.0);
                        let x = p.place(case.lift(q));
                        // the later section that holds x, by its plane
                        let (mut lo, mut hi) = (phi + 0.75 * TAU, phi + 1.25 * TAU);
                        if hi > turns * TAU || case.off(lo, x) <= 0.0 || case.off(hi, x) >= 0.0 {
                            continue;
                        }
                        for _ in 0..24 {
                            let mid = 0.5 * (lo + hi);
                            if case.off(mid, x) > 0.0 {
                                lo = mid;
                            } else {
                                hi = mid;
                            }
                        }
                        let (deep, _) = case.depth(outline, lo, x);
                        assert!(deep < 0.01, "{what}: {deep} deep at {phi} from {q:?}");
                    }
                }
            }
        }
    }
    assert!(met >= 30 && clear >= 20, "{met} meet, {clear} stay apart");
}

/// The units spent: none where the profile's height keeps the coils apart, one section's where
/// they plainly meet, and a search where they come close.
#[test]
fn the_search_is_spent_only_where_coils_come_close() {
    let counted = |outline: &[Segment], a: f64, pitch: f64, shape: Shape| {
        Case::new((a, pitch, 2.0), 0.0, shape).read(outline, |run, c| {
            let (found, n) = searched(c, run.rise);
            (found.is_some(), n)
        })
    };
    let reads = |outline: &[Segment], a, pitch| counted(outline, a, pitch, Shape::PLAIN);
    let three = disc(0.0, 0.0, 3.0);
    assert_eq!(reads(&three, 10.0, 8.0), (false, 0), "2 apart");
    // a place read costs a unit, and up to two more where it is near the next section
    let within = |(met, n): (bool, u64), want: bool, most: u64, what: &str| {
        assert!(met == want && n > 0 && n <= most, "{what}: {met} {n}");
    };
    within(reads(&three, 10.0, 5.0), true, 3 * 64, "1 into each other");
    within(reads(&three, 10.0, 6.03), false, 3 * 126, "0.002 apart");
    let bar = polygon(&[(-2.0, -1.0), (2.0, -1.0), (2.0, 1.0), (-2.0, 1.0)]);
    assert_eq!(reads(&bar, 10.0, 6.0), (false, 0), "a bar well apart");
    within(
        reads(&bar, 10.0, 4.4),
        false,
        6 * 3676,
        "a bar that turns by",
    );
    // Kept upright to the axis every section stands alike, so one is read: its 64 points, and at
    // most 31 more to refine each. The bar leans 36.9 degrees (`Case::new`), 2 / 0.8 = 2.5 tall
    // along the axis at any radius.
    let axis = Vec3::new(1.0, 2.0, 2.0).normalized().unwrap();
    let (_, upright) = laws(axis)[3];
    let (met, n) = counted(&bar, 10.0, 2.6, upright);
    assert!(
        !met && n <= 6 * 64 * 32,
        "{met} {n} units for an upright bar"
    );
    assert!(counted(&bar, 10.0, 2.4, upright).0, "too low a pitch");
}

/// Pieces of one helix are one run; a helix of another pitch starts its own.
#[test]
fn pieces_of_one_helix_run_on() {
    let piece = |z: f64, turns: f64, rise: f64| Piece::Helix {
        centre: Point3::new(0.0, 0.0, z),
        axis: UnitVec3::Z,
        start: Point3::new(10.0, 0.0, z),
        angle: turns * TAU,
        rise,
    };
    let res = Document::default().resolution();
    let of = |pieces: &[Piece]| {
        let (mut budget, stop) = (Budget::unlimited(), scx_num::budget::Stop::new());
        let mut spend = Spend::new(&mut budget, &stop);
        runs(&Path::new(pieces, res).unwrap(), 1e-8, &mut spend).unwrap()
    };
    let b = 5.0 / TAU;
    let one = of(&[piece(0.0, 1.0, b), piece(5.0, 1.0, b), piece(10.0, 2.0, b)]);
    assert_eq!(one.len(), 1);
    assert!((one[0].angle - 4.0 * TAU).abs() < 1e-12 && one[0].at == [0.0, 1.0]);
    let two = of(&[piece(0.0, 1.0, b), piece(5.0, 1.0, 1.5 * b)]);
    assert_eq!(two.len(), 2);
    assert_eq!((two[0].piece, two[1].piece), (0, 1));
}

/// A ring of `n` cubics about `(0, 0)` that waves between the radii 2 and 2.4.
fn wavy(n: usize) -> Vec<Segment> {
    let (r, w) = (2.2, 0.2);
    let k = 12.0;
    let point = |t: f64| {
        let (s, c) = fmath::sin_cos(t);
        let r = r + w * fmath::sin(k * t);
        at(r * c, r * s)
    };
    let slope = |t: f64| {
        let (s, c) = fmath::sin_cos(t);
        let (r, d) = (r + w * fmath::sin(k * t), w * k * fmath::cos(k * t));
        Vec2::new(d * c - r * s, d * s + r * c)
    };
    let step = TAU / n as f64;
    (0..n)
        .map(|i| {
            let (a, b) = (step * i as f64, step * ((i + 1) % n) as f64);
            let (p, q) = (point(a), point(b));
            Segment::Cubic {
                start: p,
                c1: p + slope(a) * (step / 3.0),
                c2: q - slope(b) * (step / 3.0),
                end: q,
            }
        })
        .collect()
}

/// What a long outline costs is charged: more with more segments, and a grant one short of it ends
/// the search as a limit, never as an answer. A growing profile is read at every section.
#[test]
fn a_long_outline_is_paid_and_ends_with_the_grant() {
    let grown = Shape {
        end_scale: 1.05,
        ..Shape::PLAIN
    };
    let asked = |n: usize, limit: u64| {
        // the turns are 4.98 apart and the ring reaches 2.52 at most, 4.8 across as drawn
        Case::new((10.0, 4.95, 3.0), 0.0, grown).read(&wavy(n), |run, c| {
            let mut budget = Budget::new(limit);
            let stop = scx_num::budget::Stop::new();
            let found = c.meet(run.rise, DEEP * ZONE, &mut Spend::new(&mut budget, &stop));
            (found.map(|s| s.is_some()), budget.used())
        })
    };
    let (few, some) = asked(48, u64::MAX);
    let (many, all) = asked(192, u64::MAX);
    assert_eq!((few, many), (Ok(false), Ok(false)));
    assert!(all > 3 * some, "{some} for 48 segments, {all} for 192");
    let (spent, _) = asked(192, all - 1);
    assert_eq!(spent.unwrap_err().kind(), ErrorKind::Exhausted);
    assert_eq!(asked(192, all), (Ok(false), all), "just enough");
}

/// A stop set from another thread ends the search on its way: this one would run for minutes.
#[test]
fn a_stop_ends_the_search_on_its_way() {
    let grown = Shape {
        end_scale: 1.05,
        ..Shape::PLAIN
    };
    let outline = wavy(3000);
    let stop = scx_num::budget::Stop::new();
    let (found, units) = Case::new((10.0, 4.95, 60.0), 0.0, grown).read(&outline, |run, c| {
        let mut budget = Budget::unlimited();
        let found = std::thread::scope(|threads| {
            threads.spawn(|| {
                std::thread::sleep(core::time::Duration::from_millis(50));
                stop.set();
            });
            c.meet(run.rise, DEEP * ZONE, &mut Spend::new(&mut budget, &stop))
        });
        (found, budget.used())
    });
    assert_eq!(found.unwrap_err().kind(), ErrorKind::Cancelled);
    assert!(units > 0, "stopped before the first place");
}

/// The pitch a refusal names is one the search finds clear, for a small cost whatever the outline,
/// and also with next to nothing left to spend.
#[test]
fn the_pitch_named_is_clear_and_cheap() {
    let slab = polygon(&[(-3.0, -1.0), (3.0, -1.0), (3.0, 1.0), (-3.0, 1.0)]);
    for (what, outline) in [
        ("disc", disc(0.0, 0.0, 3.0)),
        ("slab", slab),
        ("wavy", wavy(200)),
    ] {
        Case::new((10.0, 4.0, 3.0), 0.0, Shape::PLAIN).read(&outline, |run, c| {
            assert!(searched(c, run.rise).0.is_some(), "{what}: meets at 4");
            for limit in [u64::MAX, 100, 0] {
                let (mut budget, stop) = (Budget::new(limit), scx_num::budget::Stop::new());
                let needs = c.clear_pitch(&mut Spend::new(&mut budget, &stop)).unwrap();
                assert!(needs > 4.0 && needs < 7.0, "{what}: {needs}");
                assert!(budget.used() <= PITCH_WORK.min(limit), "{what}");
                let (met, _) = searched(c, needs / TAU);
                assert!(met.is_none(), "{what}: meets at {needs}");
            }
        });
    }
}

/// The whole rule on `case`, with a grant and a stop.
fn ruled(
    case: &Case,
    outline: &[Segment],
    lift: &dyn Fn(Point2) -> Point3,
    limit: u64,
    stop: &scx_num::budget::Stop,
) -> (Result<(), MakeError>, u64) {
    let mut budget = Budget::new(limit);
    let got = case.carried(outline, lift, |carried| {
        clear(&case.path, carried, &mut Spend::new(&mut budget, stop))
    });
    (got, budget.used())
}

/// Coils that the profile's height keeps apart cost nothing of the outline however long it is, a
/// few steps for each piece of the path, and a stop that is set is seen without a unit to spend.
#[test]
fn coils_far_apart_cost_nothing_of_the_outline() {
    let cancelled = scx_num::budget::Stop::new();
    cancelled.set();
    for n in [30, 300, 3000] {
        let ring = wavy(n);
        for (count, most) in [(1, 0), (3, 1), (40, 15)] {
            let case = Case::chain(count, (10.0, 8.0, 1.5));
            let lift = |q: Point2| case.lift(q);
            let going = scx_num::budget::Stop::new();
            let (got, used) = ruled(&case, &ring, &lift, u64::MAX, &going);
            assert_eq!(got, Ok(()), "{n} segments, {count} helices");
            assert!(used <= most, "{n} segments, {count} helices: {used}");
            let (got, _) = ruled(&case, &ring, &lift, 0, &cancelled);
            assert_eq!(got.unwrap_err().kind(), ErrorKind::Cancelled, "{n} {count}");
        }
    }
}

/// Several helices whose coils come close without meeting: the outline is taken in once for all of
/// them, each is searched, and a stop that arrives as the last is set up ends the rule there.
#[test]
fn a_late_stop_is_seen_on_the_way_to_a_clear_answer() {
    use core::sync::atomic::{AtomicUsize, Ordering};
    // a turned square whose corners never face each other
    let square = polygon(&[(-1.78, -1.78), (1.78, -1.78), (1.78, 1.78), (-1.78, 1.78)]);
    let of = |count: usize, stop_at: usize| {
        let case = Case::chain(count, (10.0, 5.0, 1.5));
        let stop = scx_num::budget::Stop::new();
        let lifts = AtomicUsize::new(0);
        let lift = |q: Point2| {
            if lifts.fetch_add(1, Ordering::Relaxed) + 1 == stop_at {
                stop.set();
            }
            case.lift(q)
        };
        let (got, used) = ruled(&case, &square, &lift, u64::MAX, &stop);
        (got, used, lifts.into_inner())
    };
    let (one, spent, _) = of(1, usize::MAX);
    let (all, whole, lifts) = of(3, usize::MAX);
    assert_eq!((one, all), (Ok(()), Ok(())));
    assert!(
        2 * whole > 3 * spent && spent > 0,
        "{spent} for one, {whole} for three"
    );
    let (late, used, _) = of(3, lifts);
    assert_eq!(late.unwrap_err().kind(), ErrorKind::Cancelled);
    assert!(used >= spent && used < whole, "{used} of {whole}");
}

/// The nearest mark each way round a closed row, against a walk from every place.
#[test]
fn exits_are_the_nearest_marks_either_way() {
    let of = |c: u8| match c {
        b'x' => Some(true),
        b'|' => Some(false),
        _ => None,
    };
    for row in [
        "", "...", "x", "|", "..x..|..", "|..x", "x.|.|..", "||.x|.", "......x",
    ] {
        let marks: Vec<Option<bool>> = row.bytes().map(of).collect();
        let n = marks.len();
        let walk = |j: usize, on: usize| (0..n).find_map(|i| marks[(j + i * on) % n]);
        let want: Vec<bool> = (0..n)
            .map(|j| walk(j, 1) == Some(true) || walk(j, n - 1) == Some(true))
            .collect();
        assert_eq!(exits(marks.iter().copied()), want, "{row}");
    }
}

/// The work spent on naming a pitch is booked when a stop ends it.
#[test]
fn a_stop_while_a_pitch_is_named_books_the_work() {
    let outline = wavy(3000);
    let stop = scx_num::budget::Stop::new();
    let (got, used) = Case::new((10.0, 4.6, 3.0), 0.0, Shape::PLAIN).read(&outline, |_, c| {
        let mut budget = Budget::unlimited();
        let got = std::thread::scope(|threads| {
            threads.spawn(|| {
                std::thread::sleep(core::time::Duration::from_millis(20));
                stop.set();
            });
            c.clear_pitch(&mut Spend::new(&mut budget, &stop))
        });
        (got, budget.used())
    });
    assert_eq!(got.unwrap_err().kind(), ErrorKind::Cancelled);
    assert!(used > 0 && used < PITCH_WORK, "{used}");
}

/// With nothing left to narrow it, the pitch named is the one the profile's height clears, and it
/// still clears by the height alone when a sweep asks with it.
#[test]
fn a_pitch_named_by_the_height_clears_when_asked_again() {
    let stop = scx_num::budget::Stop::new();
    for (r, a, pitch) in [
        (1.05, 10.0, 1.0),
        (3.0, 10.0, 5.0),
        (0.4, 7.3, 0.31),
        (2.9, 3.1, 4.0),
    ] {
        let what = format!("disc {r} on radius {a}");
        let outline = disc(0.0, 0.0, r);
        let named = Case::new((a, pitch, 2.0), 0.0, Shape::PLAIN).read(&outline, |_, c| {
            let mut budget = Budget::new(0);
            c.clear_pitch(&mut Spend::new(&mut budget, &stop)).unwrap()
        });
        assert!(least((a, r), named / TAU).is_none(), "{what}: {named}");
        let again = Case::new((a, named, 2.0), 0.0, Shape::PLAIN);
        let (got, _) = ruled(&again, &outline, &|q| again.lift(q), u64::MAX, &stop);
        assert_eq!(got, Ok(()), "{what}: {named}");
    }
}
