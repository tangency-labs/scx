// Written for solidcorex. Apache-2.0.
//! The coil rule against the sweep's own placements ([`placement_at`]): a place it finds lies in
//! both sections, and a dense walk finds none it missed.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::Document;
use scx_num::frame::{Frame, Sense};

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

    fn read<T>(&self, outline: &[Segment], f: impl FnOnce(&Run, &Coils<'_>) -> T) -> T {
        let ends: Vec<f64> = self.path.joints().map(|(_, f, _)| f).chain([1.0]).collect();
        let placed: Vec<Placement> = ends.iter().map(|&f| self.place(f).0).collect();
        let lift = |q: Point2| self.lift(q);
        let carried = Carriage {
            shape: self.shape,
            outer: outline,
            lift: &lift,
            stations: (&ends, &placed),
            every: farthest(outline) * self.shape.end_scale.max(1.0),
            zone: ZONE,
        };
        let run = runs(&self.path, 1e-8)[0];
        f(&run, &Coils::new(&run, &carried).unwrap())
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
                let found = case.read(outline, |run, c| c.meet(run.rise, DEEP * ZONE, &mut 0));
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

/// The reads spent: none where the profile's height keeps the coils apart, one section's where
/// they plainly meet, and a search where they come close.
#[test]
fn the_search_is_spent_only_where_coils_come_close() {
    let counted = |outline: &[Segment], a: f64, pitch: f64, shape: Shape| {
        Case::new((a, pitch, 2.0), 0.0, shape).read(outline, |run, c| {
            let mut n = 0;
            (c.meet(run.rise, DEEP * ZONE, &mut n).is_some(), n)
        })
    };
    let reads = |outline: &[Segment], a, pitch| counted(outline, a, pitch, Shape::PLAIN);
    let three = disc(0.0, 0.0, 3.0);
    assert_eq!(reads(&three, 10.0, 8.0), (false, 0), "2 apart");
    assert_eq!(reads(&three, 10.0, 5.0), (true, 64), "1 into each other");
    assert_eq!(reads(&three, 10.0, 6.03), (false, 126), "0.002 apart");
    let bar = polygon(&[(-2.0, -1.0), (2.0, -1.0), (2.0, 1.0), (-2.0, 1.0)]);
    assert_eq!(reads(&bar, 10.0, 6.0), (false, 0), "a bar well apart");
    assert_eq!(reads(&bar, 10.0, 4.4), (false, 3676), "a bar that turns by");
    // Kept upright to the axis every section stands alike, so one is read: its 64 points, and at
    // most 31 more to refine each. The bar leans 36.9 degrees (`Case::new`), 2 / 0.8 = 2.5 tall
    // along the axis at any radius.
    let axis = Vec3::new(1.0, 2.0, 2.0).normalized().unwrap();
    let (_, upright) = laws(axis)[3];
    let (met, n) = counted(&bar, 10.0, 2.6, upright);
    assert!(!met && n <= 64 * 32, "{met} {n} reads for an upright bar");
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
    let of = |pieces: &[Piece]| runs(&Path::new(pieces, res).unwrap(), 1e-8);
    let b = 5.0 / TAU;
    let one = of(&[piece(0.0, 1.0, b), piece(5.0, 1.0, b), piece(10.0, 2.0, b)]);
    assert_eq!(one.len(), 1);
    assert!((one[0].angle - 4.0 * TAU).abs() < 1e-12 && one[0].at == [0.0, 1.0]);
    let two = of(&[piece(0.0, 1.0, b), piece(5.0, 1.0, 1.5 * b)]);
    assert_eq!(two.len(), 2);
    assert_eq!((two[0].piece, two[1].piece), (0, 1));
}
