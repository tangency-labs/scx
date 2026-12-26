// Written for solidcorex. Apache-2.0.
//! Faces whose loops, about the normal the file gives them, bound nothing their surface has: the
//! loops run the wrong way round for the face's `same_sense` (row PF8763).
//!
//! A cone ends at its tip. A face of one rim that runs away from it goes on for ever, and a loop
//! through the tip has nothing on its outside: no face is there, and the other side of the loop is
//! the face. On a sphere a seam that a loop runs out and back along to a pole lies on the face, and
//! the pole with it. The surface and the loops say so alone, with no face beside them asked: the
//! face is turned over before it gets its seam, its loops kept ([`Note::TurnedFace`]), as
//! [`Assembler::write_faces`] turns one that has its seam.
//!
//! [`Assembler::write_faces`]: crate::assemble::Assembler
//! [`Note::TurnedFace`]: crate::import::Note::TurnedFace

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::EdgeId;
use scx_curve::Curve;
use scx_num::fmath::{atan2, ln};
use scx_num::frame::{Frame, Sense};
use scx_surface::Surface;

use super::about::{Perpendicular, open_area};
use super::outside::{crossed_out, off_the_pole, outward};
use super::{Lifted, Result, TURN, poles};
use crate::assemble::Assembler;
use crate::import::{BuildError, Note, Waits};

/// Whether the face left of `rim`, the one loop of a face that winds round `surface` (about the
/// natural normal), runs off it: away from the one pole the surface has, a cone's tip.
pub(super) fn runs_off(surface: &Surface, rim: &Lifted) -> bool {
    // Left of a loop running `+u` is `+v`. Poles are at values of `v`, and named for surfaces that
    // go round in `u`.
    let up = match rim.turns {
        [1, 0] => true,
        [-1, 0] => false,
        _ => return false,
    };
    let (lo, hi) = rim
        .uses
        .iter()
        .flat_map(|u| &u.pts)
        .map(|p| p.y)
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| {
            (lo.min(v), hi.max(v))
        });
    match poles(surface).as_slice() {
        [pole] if pole.v < lo => up,
        [pole] if pole.v > hi => !up,
        _ => false,
    }
}

impl Assembler<'_> {
    /// Turns face `fi` over, its loops kept ([`Note::TurnedFace`]). Once: a face its loops ask to
    /// turn back contradicts itself, and waits.
    pub(super) fn turn_over(&mut self, fi: usize) -> Result<()> {
        let Some(f) = self.faces.get_mut(fi) else {
            return Ok(());
        };
        let face = f.entity;
        if !self.turned_over.insert(fi) {
            return Err(BuildError::Pending {
                entity: face,
                waits: Waits::Seamless,
            });
        }
        f.natural = !f.natural;
        self.notes.push(Note::TurnedFace { face });
        Ok(())
    }

    /// Whether the one loop of face `fi` on a cone goes through the cone's tip and certainly runs
    /// clockwise about the face's normal. A cone's face ends at its tip, so it must run the other
    /// way. Of a face with more loops nothing is said: one through the tip may be a hole, and
    /// runs clockwise.
    pub(super) fn clockwise_through_tip(&self, fi: usize) -> bool {
        self.faces.get(fi).is_some_and(
            |f| matches!(f.loops.as_slice(), [l] if self.tip_way(fi, l) == Some(false)),
        )
    }

    /// Whether a loop of face `fi` on a cone but loop `rim`, which goes round the axis, goes
    /// through the tip and certainly runs clockwise: a hole that says the face's sense is right.
    pub(super) fn tip_hole_right(&self, fi: usize, rim: usize) -> bool {
        self.faces.get(fi).is_some_and(|f| {
            f.loops
                .iter()
                .enumerate()
                .any(|(i, l)| i != rim && self.tip_way(fi, l) == Some(false))
        })
    }

    /// Whether face `fi` on a sphere has a loop that goes round the sphere's axis and out and back
    /// along a seam to one pole, and says that the face holds the other: the seam lies on the
    /// face, so the face holds the pole it runs to.
    pub(super) fn seam_to_other_pole(&self, fi: usize) -> bool {
        self.seam_pole_held(fi) == Some(false)
    }

    /// Whether the pole of [`Self::seam_to_other_pole`] is on the left of the loop.
    fn seam_pole_held(&self, fi: usize) -> Option<bool> {
        let f = self.faces.get(fi)?;
        let Surface::Sphere(sphere) = &f.surface else {
            return None;
        };
        let [l] = f.loops.as_slice() else {
            return None;
        };
        let rest = crossed_out(l);
        if rest.is_empty() || rest.len() == l.len() {
            return None;
        }
        let (frame, reach) = (sphere.frame(), self.allowance());
        let z = frame.z().as_vec();
        let seam_ends = || {
            l.iter()
                .filter(|&&(e, _)| rest.iter().all(|&(g, _)| g != e))
                .filter_map(|&(e, _)| self.edge_in(e))
                .flat_map(|x| x.ends)
                .filter_map(|v| self.point_of(v))
        };
        let [there, back] = [1.0, -1.0].map(|way| {
            let pole = frame.origin() + z * (way * sphere.radius().mm());
            seam_ends().any(|p| (p - pole).length() <= reach)
        });
        if there == back {
            return None;
        }
        let about = Perpendicular::from_frame(frame, TURN);
        let out = outward(&f.surface, &about, super::outside::EQUATOR)? > 0.0;
        let turns = self.sweep(&about, &rest)?.turns;
        if turns.abs() != 1 {
            return None;
        }
        // Anticlockwise about the outward normal, a loop has the end its axis points to.
        Some(((turns > 0) == (out == f.natural)) == there)
    }

    /// Whether loop `l` of face `fi` on a cone, one that goes through the cone's tip, runs
    /// anticlockwise about the face's normal. `None` where another surface or loop, or not certain.
    ///
    /// By the area `-∮ h dθ` the loop encloses in the angle `θ` about the axis and the height
    /// `h` along it from the tip. At the tip the angle jumps and `h` is 0, and along a ruling to
    /// the tip the angle stands, so neither adds to it.
    fn tip_way(&self, fi: usize, l: &[(EdgeId, Sense)]) -> Option<bool> {
        let f = self.faces.get(fi)?;
        let Surface::Cone(cone) = &f.surface else {
            return None;
        };
        let (tip, tol) = (cone.pole().point, self.allowance());
        let axis = cone.frame();
        let frame = Frame::new(tip, axis.z().as_vec(), axis.x().as_vec())?;
        let about = Perpendicular::from_frame(&frame, TURN);
        let ruling = |e: EdgeId| {
            self.edge_in(e).is_some_and(|x| {
                matches!(x.curve, Curve::Line(_))
                    && x.ends
                        .iter()
                        .any(|&v| self.point_of(v).is_some_and(|p| (p - tip).length() <= tol))
            })
        };
        if !l.iter().any(|&(e, _)| ruling(e)) {
            return None;
        }
        let (mut area, mut error) = (0.0, 0.0);
        let mut run: Vec<(EdgeId, Sense)> = Vec::new();
        let mut runs = Vec::new();
        for (e, s) in crossed_out(l) {
            if ruling(e) {
                let x = self.edge_in(e)?;
                let ends = [x.interval.min(), x.interval.max()].map(|t| {
                    let d = x.curve.point(t) - tip;
                    [frame.x(), frame.y(), frame.z()].map(|axis| d.dot(axis.as_vec()))
                });
                error += ruling_error(ends, tol)?;
                runs.push(core::mem::take(&mut run));
            } else {
                run.push((e, s));
            }
        }
        runs.push(run);
        for run in runs.iter().filter(|r| !r.is_empty()) {
            let [a, e] = open_area(&self.fine_pieces(&about, run)?, tol)?;
            area += a;
            error += e;
        }
        let way = outward(&f.surface, &about, off_the_pole(&f.surface))?;
        let natural = if f.natural { 1.0 } else { -1.0 };
        let area = way * natural * area;
        (area.abs() > error).then_some(area > 0.0)
    }
}

/// The most a line from a cone's tip, within the allowance `t` of a ruling, adds to `∮ h dθ`: its
/// two `ends`, each `[x, y, h]` from the tip in the cone's frame.
///
/// A ruling adds nothing. The line's own angle at a height `h`, `r` from the axis, is off by no
/// more than `(pi / 2) t / r`, and by no more than half a turn. By parts, with its near end at no
/// height, that is at most the height `H` at its far end times the angle there,
/// `a = (pi / 2) t H / R`, and the integral of the angle over the heights,
/// `a (1 + ln(pi H / a))` at most.
///
/// A near end off the tip may stand off the cone, higher than its distance from the axis says: on
/// a flat cone the line can turn nearly a quarter at that height. So what the line itself adds
/// ([`swing`]) is counted too, and up to half a turn at the near end's height, from where the line
/// starts to the tip.
fn ruling_error(ends: [[f64; 3]; 2], t: f64) -> Option<f64> {
    let far_off = |e: &[f64; 3]| e.iter().map(|c| c * c).sum::<f64>();
    let [near, far] = if far_off(&ends[0]) <= far_off(&ends[1]) {
        ends
    } else {
        [ends[1], ends[0]]
    };
    let h = far[2].abs();
    let a = FRAC_PI_2 * t * h / (far[0] * far[0] + far[1] * far[1]).sqrt();
    let error = a * (2.0 + ln(PI * h / a).max(0.0)) + swing([near, far])? + PI * near[2].abs();
    error.is_finite().then_some(error)
}

/// The most the line between `ends`, each `[x, y, h]`, adds to `∮ |h dθ|`. By the distance `s`
/// along it seen down the axis, from where it is nearest the axis, at a distance `p`: there
/// `h = m + k s` and `dθ = p ds / (p² + s²)`. `None` for a line along the axis.
fn swing([a, b]: [[f64; 3]; 2]) -> Option<f64> {
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    let length = (dx * dx + dy * dy).sqrt();
    if length.is_nan() || length <= 0.0 {
        return None;
    }
    let p = (a[0] * dy - a[1] * dx).abs() / length;
    let along = |e: [f64; 3]| (e[0] * dx + e[1] * dy) / length;
    let (from, to) = (along(a), along(b));
    let k = (b[2] - a[2]) / length;
    let turned = atan2(to, p) - atan2(from, p);
    // `p ∫ |s| ds / (p² + s²)`: both ways from the nearest point where the line passes it.
    let climb = |s: f64| 0.5 * p * ln((p * p + s * s) / (p * p));
    let climbed = if p <= 0.0 {
        0.0
    } else if from < 0.0 && to > 0.0 {
        climb(from) + climb(to)
    } else {
        (climb(to) - climb(from)).abs()
    };
    Some((a[2] - k * from).abs() * turned + k.abs() * climbed)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `∫ |h dθ|` along the line by short steps, graded towards the end near the axis.
    fn stepped([a, b]: [[f64; 3]; 2]) -> f64 {
        let at = |i: u32| {
            let s = f64::from(i) / 200_000.0;
            let s = s * s * s;
            let s = s * s;
            [0, 1, 2].map(|k| a[k] + (b[k] - a[k]) * s)
        };
        (0..200_000)
            .map(|i| {
                let (p, q) = (at(i), at(i + 1));
                let turn = atan2(p[0] * q[1] - p[1] * q[0], p[0] * q[0] + p[1] * q[1]);
                0.5 * (p[2] + q[2]).abs() * turn.abs()
            })
            .sum()
    }

    /// A line to a flat cone's tip whose near end is within the allowance of the tip and off the
    /// cone turns nearly a quarter at that height: the bound holds what it adds. One that is a
    /// ruling to the tip itself adds nothing, and is bounded as before.
    #[test]
    fn a_line_that_stops_short_of_the_tip_is_bounded_by_what_it_adds() {
        let t = 1e-5;
        for (near, far) in [
            ([0.0, 0.5 * t, 0.5 * t], [10.0, 0.0, 1e-3]),
            ([0.0, 0.5 * t, 0.5 * t], [10.0, 0.0, 10.0]),
            ([-0.6 * t, 0.1 * t, 0.7 * t], [10.0, 0.0, 1e-3]),
            ([0.0, 0.9 * t, 0.0], [10.0, 0.0, 5.0]),
        ] {
            let adds = stepped([near, far]);
            let most = swing([near, far]).unwrap();
            assert!(
                adds <= most * (1.0 + 1e-6),
                "{near:?} {far:?}: {adds} {most}"
            );
            assert!(most <= 1.0001 * adds, "{near:?} {far:?}: {adds} {most}");
            for ends in [[near, far], [far, near]] {
                let error = ruling_error(ends, t).unwrap();
                assert!(
                    error >= adds + PI * near[2].abs(),
                    "{ends:?}: {error} {adds}"
                );
            }
        }
        // t2's line: nearly a quarter turn at half the allowance's height or more.
        let squat = [[0.0, 0.5 * t, 0.5 * t], [10.0, 0.0, 1e-3]];
        assert!(stepped(squat) > 0.49 * PI * 0.5 * t);
        let exact = ruling_error([[0.0; 3], [10.0, 0.0, 1e-3]], t).unwrap();
        assert!(exact < 3e-8, "{exact}");
        assert_eq!(swing([[1.0, 0.0, 0.0], [1.0, 0.0, 5.0]]), None);
    }
}
