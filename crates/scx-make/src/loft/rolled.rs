// Written for solidcorex. Apache-2.0. A choice of scx's (D191): solidcore's one-rail loft runs its middle
// through the sections' middles as the plain loft does, however they lean.

//! A loft along one rail bends with its sections (PF11321).
//!
//! One rail says how far the loft reaches on its own side and nothing of the other, so the loft's middle
//! is a rule. Between two sections whose planes lean to each other the middle runs along a circular arc
//! that turns as they do, and the section is carried round it: a quarter bend between two equal circles is
//! the pipe, with the rail outside it or inside.
//!
//! **Between two sections.** `R` is the shorter turn that takes the first plane's normal to the second's,
//! by `a` about the axis `k`. The way between the sections' middles (their centroids by length) is taken
//! apart along `k` and across it. Across, it is the chord of a circular arc of the turn `a`; along, it runs
//! evenly. That is the one even screw motion that takes the first middle and normal to the second's with
//! no twist more. For no turn it is the straight way.
//!
//! **Over all sections.** Undone, those turns lay the sections in parallel planes along a straight way as
//! long as the arcs, one after another: the loft *unrolled* ([`Rolled::unrolled`]). The plain loft is
//! made there, and each of its rows is carried back by its span's motion ([`Rolled::at`]). So
//!
//! - sections that do not lean have the plain loft they always had: nothing is unrolled;
//! - the circles of a pipe round one bend lie along a line there: from two, three or four of them, evenly
//!   apart or not, the loft is that pipe (measured). Middles that do not lie so need not come to stand
//!   along a line, and nothing is said of the volume there;
//! - what the plain loft does beside the straight way between two sections (a path in space, a size that
//!   swells) it does beside the arc, and the middle has one tangent at a section, as it has unrolled.
//!
//! **Where the rail turns a corner** the sections' lean beside it is the corner's own: a bar's mitre leans
//! by half the turn and nothing bends. Along a leg the rail runs straight there is no turn. Along one that
//! bends, a mitre counts as far turned as the rail comes in, or goes on ([`Corner`]). A section that is
//! square to one leg is no mitre and turns by nothing. Parallel sections keep the loft they had there,
//! mitres or not. That is a step (PF11445): the least lean past [`PARALLEL`] bends the leg after a mitre by
//! the whole mitre, and the loft's volume can change by a tenth there.
//!
//! What stays a choice: a flat side that the rail runs in stays flat
//! ([`side_planes`](super::rails::side_planes)), so nothing turns where the turn would take it out of its
//! plane.

use scx_num::fmath;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::CompatibleCurves;

use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::rails::centroid;

/// The angle (radians) below which two sections' planes are parallel, as a span's own
/// ([`rails`](super::rails)'s `PARALLEL`).
const PARALLEL: f64 = 1e-9;

/// How far from half a turn (radians) two planes' normals are to have a shorter way.
const OPPOSITE: f64 = 1e-6;

/// The most a wire may turn from the next, as a share of `(24 tol / size)^(1/4)`: a cubic through points
/// `h` radians apart on a circle of radius `r` is `r h^4 / 24` off it at its free ends, and less inside.
const LEAST: f64 = 0.05;

/// A turn as its three columns.
pub(super) type Turn = [Vec3; 3];

pub(super) const NONE: Turn = [Vec3::X, Vec3::Y, Vec3::Z];

pub(super) fn turned(m: &Turn, v: Vec3) -> Vec3 {
    m[0] * v.x + m[1] * v.y + m[2] * v.z
}

fn back(m: &Turn, v: Vec3) -> Vec3 {
    Vec3::new(m[0].dot(v), m[1].dot(v), m[2].dot(v))
}

/// The turn by `angle` about the unit `axis`.
pub(super) fn about(axis: Vec3, angle: f64) -> Turn {
    let (s, c) = fmath::sin_cos(angle);
    NONE.map(|v| v * c + axis.cross(v) * s + axis * (axis.dot(v) * (1.0 - c)))
}

/// `a` then `b`.
pub(super) fn then(a: &Turn, b: &Turn) -> Turn {
    a.map(|v| turned(b, v))
}

/// What a rail does at a section: how it comes in and how it goes on (unit), where it turns a corner
/// there, and whether it runs straight from the section before and to the one after.
#[derive(Debug, Clone, Copy)]
pub(super) struct Corner {
    pub(super) into: Vec3,
    pub(super) on: Vec3,
    pub(super) straight: [bool; 2],
}

impl Corner {
    /// The normal `n` of the section at this corner as the span before it has it, and as the one after:
    /// each turned about the corner's axis as far as the section is a mitre of the two legs, the part of
    /// the corner between it and the nearer one. Halfway between them that is each leg's own; square to
    /// one of them it is nothing, and the section leans as it is drawn.
    pub(super) fn beside(&self, n: Vec3) -> [Vec3; 2] {
        let axis = self.into.cross(self.on);
        let Some(axis) = axis.normalized().map(UnitVec3::as_vec) else {
            return [n; 2];
        };
        let angle = |v: Vec3| fmath::atan2(self.into.cross(v).dot(axis), self.into.dot(v));
        let whole = angle(self.on);
        let part = angle(n).clamp(0.0, whole);
        let mitre = part.min(whole - part);
        [-mitre, mitre].map(|a| turned(&about(axis, a), n))
    }
}

/// How a loft's sections turn from one to the next.
pub(super) struct Rolled {
    /// The sections' middles, in space and unrolled.
    middles: Vec<[Point3; 2]>,
    /// The turn from the unrolled loft to space at each span's start.
    frames: Vec<Turn>,
    /// Each span's turn, about its axis; none for a span that does not.
    turns: Vec<Option<(Vec3, f64)>>,
}

/// A span's motion at a station: unrolled points go to `to + m (x - from)`.
pub(super) struct Motion {
    pub(super) from: Point3,
    pub(super) to: Point3,
    pub(super) m: Turn,
}

impl Motion {
    pub(super) fn point(&self, x: Point3) -> Point3 {
        self.to + turned(&self.m, x - self.from)
    }

    pub(super) fn way(&self, v: Vec3) -> Vec3 {
        turned(&self.m, v)
    }
}

impl Rolled {
    /// The turns between the planes of `normals`, each facing on along the loft, of the sections
    /// `curves`; `None` where no two neighbours turn. A section is taken as it is unless `drawn` says it
    /// has a plane, and one the rail turns a corner at has its `corners`. Nothing turns over the spans
    /// `legs`.
    ///
    /// # Errors
    ///
    /// [`LoftRefusal::Turning`] for two planes facing opposite ways: no turn between them is the shorter.
    pub(super) fn of(
        curves: &CompatibleCurves<3>,
        normals: &[Vec3],
        drawn: &[bool],
        corners: &[(usize, Corner)],
        legs: &[bool],
        apex: bool,
    ) -> Result<Option<Self>, LoftError> {
        let bad = LoftError::Defect(LoftDefect::Matching);
        let count = curves.count();
        let corner = |k: usize| {
            let at = corners.binary_search_by_key(&k, |(c, _)| *c).ok()?;
            corners.get(at).map(|(_, c)| c)
        };
        let mut turns = Vec::with_capacity(count);
        for span in 0..count.saturating_sub(1) {
            let (&n0, &n1) = (
                normals.get(span).ok_or(bad)?,
                normals.get(span + 1).ok_or(bad)?,
            );
            let (before, after) = (corner(span), corner(span + 1));
            let straight = legs.get(span) == Some(&true)
                || before.is_some_and(|c| c.straight[1])
                || after.is_some_and(|c| c.straight[0]);
            let has = |k: usize| drawn.get(k) == Some(&true);
            // (before the mitre is taken off: parallel sections do not bend, whatever the corner beside them)
            let level = angle_between(n0, n1) <= PARALLEL;
            if straight || level || !has(span) || !has(span + 1) {
                turns.push(None);
                continue;
            }
            let a = before.map_or(n0, |c| c.beside(n0)[1]);
            let b = after.map_or(n1, |c| c.beside(n1)[0]);
            let across = a.cross(b);
            let angle = angle_between(a, b);
            if core::f64::consts::PI - angle < OPPOSITE {
                return Err(LoftError::Refused(LoftRefusal::Turning { span }));
            }
            turns.push(
                across
                    .normalized()
                    .filter(|_| angle > PARALLEL)
                    .map(|k| (k.as_vec(), angle)),
            );
        }
        if turns.iter().all(Option::is_none) {
            return Ok(None);
        }
        let mut out = Self {
            middles: Vec::with_capacity(count),
            frames: Vec::with_capacity(count),
            turns,
        };
        let mut frame = NONE;
        let mut laid = Point3::ORIGIN;
        for k in 0..count {
            let curve = curves.curve(k).ok_or(bad)?;
            let middle = if apex && k + 1 == count {
                Point3::from_array(*curve.points().first().ok_or(bad)?)
            } else {
                centroid(&curve, k.min(count.saturating_sub(2)))?
            };
            match k.checked_sub(1) {
                None => laid = middle,
                Some(span) => {
                    let way = middle - out.middles.last().ok_or(bad)?[0];
                    let start = match out.turns.get(span).ok_or(bad)? {
                        Some((axis, angle)) => leaving(way, *axis, *angle),
                        None => way,
                    };
                    laid += back(&frame, start);
                    if let Some((axis, angle)) = out.turns.get(span).ok_or(bad)? {
                        frame = then(&frame, &about(*axis, *angle));
                    }
                }
            }
            out.middles.push([middle, laid]);
            out.frames.push(frame);
        }
        Ok(Some(out))
    }

    /// The axis `span` turns about, and by how much; `None` where it does not.
    pub(super) fn turn(&self, span: usize) -> Option<(Vec3, f64)> {
        self.turns.get(span).copied().flatten()
    }

    /// Every axis a span turns about.
    pub(super) fn axes(&self) -> impl Iterator<Item = Vec3> + '_ {
        self.turns.iter().flatten().map(|(axis, _)| *axis)
    }

    /// The way `v` at section `k`, unrolled.
    pub(super) fn way_back(&self, k: usize, v: Vec3) -> Vec3 {
        self.frames.get(k).map_or(v, |m| back(m, v))
    }

    /// The point `p` of section `k`, unrolled.
    pub(super) fn point_back(&self, k: usize, p: Point3) -> Point3 {
        match (self.middles.get(k), self.frames.get(k)) {
            (Some([middle, laid]), Some(frame)) => *laid + back(frame, p - *middle),
            _ => p,
        }
    }

    /// The sections `curves` laid out without their turns.
    pub(super) fn unrolled(
        &self,
        curves: &CompatibleCurves<3>,
    ) -> Result<CompatibleCurves<3>, LoftError> {
        let n = curves.knot_vector().point_count();
        let points = curves
            .points()
            .iter()
            .enumerate()
            .map(|(i, &p)| self.point_back(i / n, Point3::from_array(p)).to_array())
            .collect();
        Ok(CompatibleCurves::new(
            curves.knot_vector().clone(),
            curves.count(),
            points,
            curves.weights().map(<[f64]>::to_vec),
        )?)
    }

    /// The motion that carries the unrolled loft's row `f` of the way across `span` into its place.
    pub(super) fn at(&self, span: usize, f: f64) -> Option<Motion> {
        let ([c0, x0], [c1, x1]) = (*self.middles.get(span)?, *self.middles.get(span + 1)?);
        let frame = self.frames.get(span)?;
        let from = x0 + (x1 - x0) * f;
        Some(match self.turn(span) {
            None => Motion {
                from,
                to: c0 + (c1 - c0) * f,
                m: *frame,
            },
            Some((axis, angle)) => {
                let way = c1 - c0;
                let along = axis * axis.dot(way);
                let chord = (way - along) * (sine(f * angle / 2.0) * f / sine(angle / 2.0));
                Motion {
                    from,
                    to: c0 + along * f + turned(&about(axis, (f - 1.0) * angle / 2.0), chord),
                    m: then(frame, &about(axis, f * angle)),
                }
            }
        })
    }

    /// The normal of the plane `f` of the way across `span` between sections of normals `n0` and `n1`:
    /// what the turn leaves between the two (a mitre's lean) goes evenly.
    pub(super) fn normal(&self, span: usize, f: f64, [n0, n1]: [Vec3; 2]) -> Vec3 {
        let Some((axis, angle)) = self.turn(span) else {
            return n0 + (n1 - n0) * f;
        };
        let end = turned(&about(axis, -angle), n1);
        turned(&about(axis, f * angle), n0 + (end - n0) * f)
    }

    /// Whether a skin through two wires `f` apart on `span` may miss the arc between them by more than
    /// about `tol`, on a loft `size` across.
    pub(super) fn wide(&self, span: usize, f: f64, tol: f64, size: f64) -> bool {
        self.turn(span).is_some_and(|(_, angle)| {
            // The radius of the arc the middle runs on, and the section's reach past it.
            let radius = match (self.middles.get(span), self.middles.get(span + 1)) {
                (Some([_, a]), Some([_, b])) => a.distance(*b) / angle + size,
                _ => size,
            };
            wide_turn(f * angle, tol, radius)
        })
    }
}

/// Whether a step around a circle needs another wire (see `LEAST`).
pub(super) fn wide_turn(angle: f64, tol: f64, radius: f64) -> bool {
    angle > (24.0 * tol / radius).sqrt().sqrt().max(LEAST)
}

/// The angle (radians) between the unit vectors `a` and `b`.
fn angle_between(a: Vec3, b: Vec3) -> f64 {
    fmath::atan2(a.cross(b).length(), a.dot(b))
}

/// `sin(x) / x`.
fn sine(x: f64) -> f64 {
    if x == 0.0 { 1.0 } else { fmath::sin(x) / x }
}

/// How the arc of the turn `angle` about `axis` over the chord `way` starts, as long as the arc: the part
/// along the axis runs evenly.
fn leaving(way: Vec3, axis: Vec3, angle: f64) -> Vec3 {
    let along = axis * axis.dot(way);
    along + turned(&about(axis, -angle / 2.0), way - along) * (1.0 / sine(angle / 2.0))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use core::f64::consts::PI;

    use scx_nurbs::KnotVector;

    use super::*;

    /// Squares 2 wide about each middle, square to each normal.
    fn squares(at: &[(Point3, Vec3)]) -> (CompatibleCurves<3>, Vec<Vec3>) {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]).unwrap();
        let points = at
            .iter()
            .flat_map(|(c, n)| {
                let y = n.cross(Vec3::Z);
                [
                    (1.0, 1.0),
                    (-1.0, 1.0),
                    (-1.0, -1.0),
                    (1.0, -1.0),
                    (1.0, 1.0),
                ]
                .map(|(a, b)| (*c + y * a + Vec3::Z * b).to_array())
            })
            .collect();
        let curves = CompatibleCurves::new(knots, at.len(), points, None).unwrap();
        (curves, at.iter().map(|(_, n)| *n).collect())
    }

    /// The middle and normal at `a` round the circle of radius 40 about the origin, `z` up.
    fn round(a: f64, z: f64) -> (Point3, Vec3) {
        let (s, c) = fmath::sin_cos(a);
        (Point3::new(40.0 * c, 40.0 * s, z), Vec3::new(-s, c, 0.0))
    }

    // Unrolled, sections round a circle lie square to one line, an arc's length apart; carried back, every
    // place between is on the circle, at an even height.
    #[test]
    fn sections_round_a_circle_unroll_along_a_line() {
        let angles = [0.0, 0.3, 1.1, PI / 2.0];
        let places = angles.map(|a| round(a, 5.0 * a));
        let (curves, normals) = squares(&places);
        let rolled = Rolled::of(&curves, &normals, &[true; 4], &[], &[], false)
            .unwrap()
            .unwrap();
        let laid = rolled.unrolled(&curves).unwrap();
        for (k, a) in angles.iter().enumerate() {
            let right = Vec3::new(0.0, 40.0 * a, 5.0 * a);
            for i in 0..5 {
                let p = |k: usize| Point3::from_array(laid.points()[5 * k + i]);
                assert!((p(k) - p(0) - right).length() < 1e-12, "{k} {i}");
            }
        }
        for span in 0..3 {
            for f in [0.0, 0.25, 0.5, 1.0] {
                let a = angles[span] + f * (angles[span + 1] - angles[span]);
                let (c, n) = round(a, 5.0 * a);
                let motion = rolled.at(span, f).unwrap();
                assert!(motion.to.distance(c) < 1e-12, "{span} {f}");
                assert!((motion.way(Vec3::Y) - n).length() < 1e-14, "{span} {f}");
                let between = [normals[span], normals[span + 1]];
                assert!((rolled.normal(span, f, between) - n).length() < 1e-14);
            }
        }
    }

    // Parallel sections turn nowhere, and planes facing opposite ways are refused by name.
    #[test]
    fn no_turn_and_no_shorter_turn() {
        let at = |x: f64, n: Vec3| (Point3::new(x, 10.0 * x, 0.0), n);
        let (curves, normals) = squares(&[at(0.0, Vec3::Y), at(1.0, Vec3::Y), at(3.0, Vec3::Y)]);
        let none = Rolled::of(&curves, &normals, &[true; 3], &[], &[], false).unwrap();
        assert!(none.is_none());
        let (curves, normals) = squares(&[at(0.0, Vec3::Y), at(1.0, -Vec3::Y)]);
        assert!(matches!(
            Rolled::of(&curves, &normals, &[true; 2], &[], &[], false),
            Err(LoftError::Refused(LoftRefusal::Turning { span: 0 }))
        ));
    }

    // A leg is not turned over, though its two sections lean to each other: the turn is all in the spans beside.
    #[test]
    fn a_leg_does_not_turn() {
        let (curves, normals) = squares(&[0.0, 0.3, 1.1, 1.5].map(|a| round(a, 0.0)));
        let of =
            |legs: &[bool]| Rolled::of(&curves, &normals, &[true; 4], &[], legs, false).unwrap();
        for legs in [[false, true, false], [true, false, true]] {
            let rolled = of(&legs).unwrap();
            for (span, leg) in legs.into_iter().enumerate() {
                assert_eq!(rolled.turn(span).is_none(), leg, "{legs:?}, {span}");
            }
        }
        assert!(of(&[true; 3]).is_none());
    }

    // A mitre between straight legs leans and nothing turns; before a bend, only the bend turns.
    #[test]
    fn a_mitre_is_no_bend() {
        let turn = 0.4;
        let leg = |a: f64| Vec3::new(-fmath::sin(a), fmath::cos(a), 0.0);
        let places = [
            (Point3::new(0.0, -30.0, 0.0), leg(0.0)),
            (Point3::ORIGIN, leg(turn / 2.0)),
            (Point3::ORIGIN + leg(turn) * 30.0, leg(turn)),
        ];
        let (curves, normals) = squares(&places);
        let corner = |straight| Corner {
            into: leg(0.0),
            on: leg(turn),
            straight,
        };
        let of = |c| Rolled::of(&curves, &normals, &[true; 3], &[(1, c)], &[], false).unwrap();
        assert!(of(corner([true; 2])).is_none());
        assert!(of(corner([false; 2])).is_none());
        let mut bent = normals.clone();
        bent[2] = leg(turn + 0.5);
        let c = [(1, corner([true, false]))];
        let rolled = Rolled::of(&curves, &bent, &[true; 3], &c, &[], false)
            .unwrap()
            .unwrap();
        assert!(rolled.turn(0).is_none());
        assert!((rolled.turn(1).unwrap().1 - 0.5).abs() < 1e-14);
    }

    // Square to the leg the rail comes in by, a section is no mitre: parallel ones turn nowhere though the
    // rail leaves at an angle and bends back, and one that leans a little turns that little.
    #[test]
    fn a_corner_bends_no_parallel_sections() {
        let leg = |a: f64| Vec3::new(-fmath::sin(a), fmath::cos(a), 0.0);
        let places = [-30.0, 0.0, 20.0].map(|y| (Point3::new(0.0, y, 0.0), Vec3::Y));
        let (curves, normals) = squares(&places);
        let corner = Corner {
            into: Vec3::Y,
            on: leg(0.8),
            straight: [true, false],
        };
        let of =
            |n: &[Vec3]| Rolled::of(&curves, n, &[true; 3], &[(1, corner)], &[], false).unwrap();
        assert!(of(&normals).is_none());
        let mut leaning = normals;
        leaning[2] = leg(1e-3);
        let turn = of(&leaning).unwrap().turn(1).unwrap().1;
        assert!((turn - 1e-3).abs() < 1e-14, "{turn}");
    }

    // Parallel sections with the rail's mitre at the middle one: the leg that bends turns by nothing either,
    // from either end. With the end section leaning a little, that leg turns by the mitre less the lean, or
    // and the lean.
    #[test]
    fn a_mitre_bends_no_parallel_sections() {
        let leg = |a: f64| Vec3::new(-fmath::sin(a), fmath::cos(a), 0.0);
        let places = [-30.0, 0.0, 20.0].map(|y| (Point3::new(0.0, y, 0.0), Vec3::Y));
        let (curves, normals) = squares(&places);
        for (straight, end, bent, right) in [
            ([true, false], 2, 1, 0.4 - 1e-3),
            ([false, true], 0, 0, 0.4 + 1e-3),
        ] {
            let corner = Corner {
                into: leg(-0.4),
                on: leg(0.4),
                straight,
            };
            let of = |n: &[Vec3]| {
                Rolled::of(&curves, n, &[true; 3], &[(1, corner)], &[], false).unwrap()
            };
            assert!(of(&normals).is_none(), "{straight:?}");
            let mut leaning = normals.clone();
            leaning[end] = leg(1e-3);
            let rolled = of(&leaning).unwrap();
            assert!(rolled.turn(1 - bent).is_none(), "{straight:?}");
            let turn = rolled.turn(bent).unwrap().1;
            assert!((turn - right).abs() < 1e-14, "{straight:?}: {turn}");
        }
    }
}
