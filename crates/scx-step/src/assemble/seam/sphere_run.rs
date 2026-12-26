// Written for solidcorex. Apache-2.0.
//! Which side of its rims each face of a run on one sphere is (row PF8246).
//!
//! A loop on a sphere bounds the regions on both its sides alike, and a file may have it the wrong
//! way round. The faces beside it on the same sphere tell. Two faces of a closed shell run an edge
//! they share against each other, so a run of discs (faces of one loop that nowhere meets itself)
//! joined by such edges has two readings, one the other with every loop reversed. A reading is
//! ruled out by what no body has:
//!
//! - **Areas** that are together more than the sphere's: the faces of a body do not overlap. A
//!   disc is the rest of the sphere in the other reading, so `n` discs of area `S` in all are
//!   there `n` spheres less `S`, more than one sphere for two discs or more that leave some of it
//!   free. Two discs that share all their edges are the whole sphere, and both readings are the
//!   same two faces.
//! - **A point** that two of them certainly hold.
//!
//! Only where one reading is ruled out and the other is not is the run settled. Areas and points
//! are certified ([`sweep`]), and nothing depends on the sphere's frame, on where its poles are or
//! on the faces' order.
//!
//! [`sweep`]: super::about::sweep

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::TAU;

use scx_brep::EdgeId;
use scx_num::frame::{Frame, Sense};
use scx_num::math::UnitVec3;
use scx_num::vector3d::Vec3;
use scx_surface::{Sphere, Surface};

use super::outside::{about_axis, same_sphere};
use crate::assemble::{Assembler, BuildError, FaceIn, Result, reversed};

/// What is certain of the region of a sphere on the left of a loop.
struct Held {
    /// Its area, in square millimetres, and the most that is off by.
    area: f64,
    error: f64,
    /// Whether it holds each end of each of [`axes`]; `None` where the loop comes too near one.
    ends: [Option<[bool; 2]>; AXES],
}

/// How many [`axes`] a loop is swept about.
const AXES: usize = 7;

/// Whether face `f`, on `sphere`, looks away from its centre.
pub(super) fn outwards(f: &FaceIn, sphere: &Sphere) -> bool {
    f.natural == (sphere.sense() == Sense::Forward)
}

/// The one loop of face `f`, on `sphere`, about the sphere's outward normal.
fn about_outward(f: &FaceIn, sphere: &Sphere) -> Option<Vec<(EdgeId, Sense)>> {
    let l = f.loops.first()?;
    Some(if outwards(f, sphere) {
        l.clone()
    } else {
        reversed(l)
    })
}

impl Assembler<'_> {
    /// Turns every face whose loops the run of faces it is in, on its one sphere, says are the
    /// wrong way round ([`Note::TurnedFace`]), and returns the faces of the runs so settled. A
    /// run whose edges contradict each other both ways, or whose areas do not certainly rule one
    /// of its readings out, stays as read.
    ///
    /// [`Note::TurnedFace`]: crate::import::Note::TurnedFace
    pub(super) fn settle_sphere_runs(&mut self) -> BTreeSet<usize> {
        let mut settled = BTreeSet::new();
        let mut seen = BTreeSet::new();
        for start in 0..self.faces.len() {
            if seen.contains(&start) {
                continue;
            }
            let Some(run) = self.sphere_run(start) else {
                continue;
            };
            seen.extend(run.faces.keys().copied());
            let Some(turned) = self.reading(&run) else {
                continue;
            };
            settled.extend(run.faces.keys().copied());
            for fi in turned {
                self.turn_rim(fi);
            }
        }
        settled
    }

    /// Whether face `f` has one loop that nowhere meets itself, and no point elsewhere: on a
    /// sphere the loop has a disc on each side.
    fn is_disc(&self, f: &FaceIn) -> bool {
        let [l] = f.loops.as_slice() else {
            return false;
        };
        let mut starts = BTreeSet::new();
        l.iter()
            .all(|&u| self.start_of(u).is_some_and(|v| starts.insert(v)))
            && self.points_on_loops(f)
    }

    /// The discs reached from face `start`, on a sphere, across edges two faces of one shell
    /// share, each on `start`'s sphere within the allowance and looking the same way.
    fn sphere_run(&self, start: usize) -> Option<Run> {
        let first = self.faces.get(start).filter(|f| self.is_disc(f))?;
        let Surface::Sphere(sphere) = &first.surface else {
            return None;
        };
        let look = outwards(first, sphere);
        let reach = self.allowance();
        let mut run = Run {
            sphere: *sphere,
            faces: BTreeMap::from([(start, false)]),
            agrees: true,
        };
        let mut next = vec![start];
        while let Some(fi) = next.pop() {
            let (Some(f), Some(&turned)) = (self.faces.get(fi), run.faces.get(&fi)) else {
                continue;
            };
            for &(e, way) in f.loops.iter().flatten() {
                let Some((gi, theirs)) = self.neighbours.across(fi, e) else {
                    continue;
                };
                let kin = self.faces.get(gi).is_some_and(|g| {
                    g.shell == first.shell
                        && self.is_disc(g)
                        && matches!(&g.surface, Surface::Sphere(s)
                            if same_sphere(sphere, s, reach) && outwards(g, s) == look)
                });
                if !kin {
                    continue;
                }
                // Read so that the two run the edge against each other.
                let want = turned != (theirs == way);
                match run.faces.get(&gi) {
                    None => {
                        run.faces.insert(gi, want);
                        next.push(gi);
                    }
                    Some(&t) => run.agrees &= t == want,
                }
            }
        }
        Some(run)
    }

    /// The faces of `run` to turn for its one reading that is not ruled out; `None` where it is
    /// one face, or neither reading or both are left.
    fn reading(&self, run: &Run) -> Option<Vec<usize>> {
        if run.faces.len() < 2 || !run.agrees {
            return None;
        }
        let turn = |other: bool| {
            run.faces
                .iter()
                .filter_map(|(&fi, &t)| (t != other).then_some(fi))
                .collect::<Vec<usize>>()
        };
        if self.halves_of_a_ball(run) {
            // Both readings are the same two faces: the first stays as read.
            return Some(turn(false));
        }
        // The largest the sphere may be: one within the allowance of the first face's.
        let r = run.sphere.radius().mm();
        let whole = 2.0 * TAU * r * r;
        let grown = r + self.allowance();
        let most = 2.0 * TAU * grown * grown * (1.0 + 1e-12);
        let held: Vec<(bool, Held)> = run
            .faces
            .iter()
            .map(|(&fi, &t)| Some((t, self.held(fi, &run.sphere)?)))
            .collect::<Option<_>>()?;
        let ruled_out = |other: bool| {
            let (mut sum, mut error) = (0.0, 0.0);
            let mut taken = [[false; 2]; AXES];
            let mut twice = false;
            for (t, h) in &held {
                let turned = *t != other;
                sum += if turned { whole - h.area } else { h.area };
                error += h.error;
                for (taken, ends) in taken.iter_mut().zip(h.ends) {
                    for (taken, holds) in taken.iter_mut().zip(ends.into_iter().flatten()) {
                        let holds = holds != turned;
                        twice |= *taken && holds;
                        *taken |= holds;
                    }
                }
            }
            twice || sum - error > most
        };
        match [ruled_out(false), ruled_out(true)] {
            [false, true] => Some(turn(false)),
            [true, false] => Some(turn(true)),
            _ => None,
        }
    }

    /// Whether `run` is two faces that share all their edges: the whole sphere.
    fn halves_of_a_ball(&self, run: &Run) -> bool {
        let edges = |fi: &usize| -> BTreeSet<EdgeId> {
            self.faces
                .get(*fi)
                .into_iter()
                .flat_map(|f| f.loops.iter().flatten())
                .map(|&(e, _)| e)
                .collect()
        };
        let mut faces = run.faces.keys();
        matches!(
            [faces.next(), faces.next(), faces.next()],
            [Some(a), Some(b), None] if edges(a) == edges(b)
        )
    }

    /// What disc `fi` on `sphere` certainly holds of it. A sphere's area is its radius times the
    /// area in the angle about an axis and the height along it, whichever the axis, so it is read
    /// about the one it is known best by: a loop that comes near an axis tells little about it.
    // perf: seven sweeps a loop, for faces that share an edge with one on the same sphere.
    fn held(&self, fi: usize, sphere: &Sphere) -> Option<Held> {
        let f = self.faces.get(fi)?;
        let Surface::Sphere(own) = &f.surface else {
            return None;
        };
        let l = about_outward(f, own)?;
        let (centre, r) = (sphere.frame().origin(), sphere.radius().mm());
        let half = TAU * r * r;
        let mut best: Option<(f64, f64)> = None;
        let ends = axes(sphere.frame()).map(|axis| {
            let s = self.sweep(&about_axis(centre, axis)?, &l)?;
            let ends = s.ends_held()?;
            let (area, error) = (r * s.area, r * s.error);
            let area = match ends {
                [true, true] => 2.0 * half + area,
                [false, false] => area,
                _ => half + area,
            };
            if best.is_none_or(|(_, e)| error < e) {
                best = Some((area, error));
            }
            Some(ends)
        });
        let (area, error) = best?;
        Some(Held { area, error, ends })
    }

    /// No two faces of one shell lie on one side of an edge they alone share, both on one sphere:
    /// the shell is folded back on itself there and has no inside.
    ///
    /// # Errors
    ///
    /// [`BuildError::Folded`] for the first two that do.
    pub(in crate::assemble) fn unfolded_spheres(&self) -> Result<()> {
        if !self
            .faces
            .iter()
            .any(|f| matches!(f.surface, Surface::Sphere(_)))
        {
            return Ok(());
        }
        let mut uses: BTreeMap<EdgeId, Vec<(usize, Sense)>> = BTreeMap::new();
        for (fi, f) in self.faces.iter().enumerate() {
            for &(e, way) in f.loops.iter().flatten() {
                uses.entry(e).or_default().push((fi, way));
            }
        }
        let reach = self.allowance();
        for u in uses.values() {
            let [(f, a), (g, b)] = u[..] else { continue };
            let (Some(f), Some(g)) = (self.faces.get(f), self.faces.get(g)) else {
                continue;
            };
            let (Surface::Sphere(s), Surface::Sphere(o)) = (&f.surface, &g.surface) else {
                continue;
            };
            // Both about the outward normal: the same way there is the same side.
            let ways = (a == b) == (outwards(f, s) == outwards(g, o));
            if ways && f.entity != g.entity && f.shell == g.shell && same_sphere(s, o, reach) {
                return Err(BuildError::Folded {
                    face: f.entity,
                    beside: g.entity,
                });
            }
        }
        Ok(())
    }
}

/// Discs joined by edges they share on one sphere, looking the same way.
struct Run {
    /// The first face's sphere, that every other's is held to.
    sphere: Sphere,
    /// The faces, each with whether its loops are reversed where the first one's are not.
    faces: BTreeMap<usize, bool>,
    /// Whether every shared edge agrees with that.
    agrees: bool,
}

/// The axes of `frame` and the four diagonals between them.
fn axes(frame: &Frame) -> [Vec3; AXES] {
    let [x, y, z] = [frame.x(), frame.y(), frame.z()].map(UnitVec3::as_vec);
    [z, x, y, x + y + z, x + y - z, x - y + z, y + z - x]
}
