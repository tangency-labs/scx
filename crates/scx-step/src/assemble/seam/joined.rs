// Written for solidcorex. Apache-2.0.
//! A face on a sphere or a ring torus whose rims the file joins into one loop (scx#417).
//!
//! ISO 10303-42 lets a face have several bounds. A program that needs one bound runs from rim to
//! rim along an edge and back along it later, or from a rim into the face and back. Such an edge
//! looks like a seam of the surface and is none: with it in the loop the face has no bounds in uv,
//! and read so it comes in as what its rims cut off, turned over. It lies in the face, though,
//! whatever else the file has the wrong way round, so it says which side of every rim the face is.
//!
//! Before the seam pass reads what lies beside each face, such a loop is taken apart into its rims
//! ([`rims_of`]), and the edges between them are left out as an inner slit's are
//! ([`Note::SlitDropped`]). Where every rim has them on its left the face is as its sense says;
//! where every one has them on its right the sense is wrong and is turned ([`Note::TurnedFace`]).
//! Either way the face's side is settled ([`Neighbours::settled`]) and the seam pass closes it as
//! any face that is the outside of its rims. Where that does not show, the face stays as read.
//!
//! A seam of the surface itself stays: on a sphere one that reaches a pole the face holds
//! ([`Assembler::seamed_at_poles`]), on a ring those the loops bound a region with.
//!
//! [`Neighbours::settled`]: super::Neighbours::settled

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, UvSide};
use scx_num::frame::Sense;
use scx_surface::{Sphere, Surface};

use super::slit::slit_path;
use super::sphere_run::outwards;
use super::{Work, poles};
use crate::assemble::{Assembler, FaceIn, Result, reversed};
use crate::import::Note;

/// A loop's uses.
type Loop = Vec<(EdgeId, Sense)>;

/// The rims of `loops` and the edges the loops run out and back along: each of those two uses
/// is cut out and what it joined is joined past it, so a loop that runs along edges between
/// rims falls into the rims, wherever it starts. `None` where no edge is used so, or one is used
/// more often or twice the same way.
fn rims_of(loops: &[Loop]) -> Option<(Vec<Loop>, BTreeSet<EdgeId>)> {
    let uses: Vec<(EdgeId, Sense)> = loops.iter().flatten().copied().collect();
    let mut next: Vec<usize> = Vec::with_capacity(uses.len());
    for l in loops {
        let first = next.len();
        next.extend((1..=l.len()).map(|i| first + i % l.len()));
    }
    let mut at: BTreeMap<EdgeId, usize> = BTreeMap::new();
    let mut back: Vec<Option<usize>> = vec![None; uses.len()];
    let mut between = BTreeSet::new();
    for (i, &(e, s)) in uses.iter().enumerate() {
        let Some(&j) = at.get(&e) else {
            at.insert(e, i);
            continue;
        };
        let (&(_, other), slot) = (uses.get(j)?, back.get_mut(j)?);
        if other == s || slot.replace(i).is_some() {
            return None;
        }
        *back.get_mut(i)? = Some(j);
        between.insert(e);
    }
    if between.is_empty() {
        return None;
    }
    let mut seen = vec![false; uses.len()];
    let mut rims = Vec::new();
    for start in 0..uses.len() {
        if back.get(start)?.is_some() || *seen.get(start)? {
            continue;
        }
        let mut rim = Vec::new();
        let mut i = start;
        // Every use is passed at most once: the walk is one cycle of a permutation.
        while !core::mem::replace(seen.get_mut(i)?, true) {
            rim.push(*uses.get(i)?);
            i = *next.get(i)?;
            while let Some(j) = *back.get(i)? {
                i = *next.get(j)?;
            }
        }
        rims.push(rim);
    }
    Some((rims, between))
}

/// `loops`, each run the other way.
fn turned(loops: &[Loop]) -> Vec<Loop> {
    loops.iter().map(|l| reversed(l)).collect()
}

impl Assembler<'_> {
    /// Takes the loops of every face whose rims are joined apart (module docs), and returns
    /// those faces: their sides are settled.
    pub(super) fn part_joined_rims(&mut self, work: &mut Work<'_>) -> Result<BTreeSet<usize>> {
        let mut parted = BTreeSet::new();
        for fi in 0..self.faces.len() {
            let Some(f) = self.faces.get(fi).filter(|f| f.points.is_empty()) else {
                continue;
            };
            // A slit apart from the rims is read on its own.
            let (slits, loops): (Vec<Loop>, Vec<Loop>) = f
                .loops
                .iter()
                .cloned()
                .partition(|l| f.loops.len() > 1 && slit_path(l).is_some());
            let closed = matches!(&f.surface, Surface::Sphere(_))
                || matches!(&f.surface, Surface::Torus(t) if t.pole().is_none());
            // Bounded by seams alone it is the whole surface, whichever way they run.
            let Some((rims, between)) = closed
                .then(|| rims_of(&loops))
                .flatten()
                .filter(|(rims, _)| !rims.is_empty())
            else {
                continue;
            };
            let right = match &f.surface {
                Surface::Sphere(s) => {
                    let ps = poles(&f.surface);
                    let winds = loops.iter().any(|l| {
                        self.lift(l, &f.surface, &ps, work)
                            .is_some_and(|x| x.turns != [0, 0])
                    });
                    self.joined_on_sphere(f, s, &rims, &between, winds, work)?
                }
                _ => self.joined_on_ring(f, &loops, &rims, &between, work)?,
            };
            let Some(right) = right else { continue };
            // An edge another face uses too lies between the two.
            if self.uses_of(&between, work)?.values().any(|&n| n != 2) {
                continue;
            }
            if let Some(f) = self.faces.get_mut(fi) {
                f.loops = rims;
                f.loops.extend(slits);
                f.marked = false;
                f.natural = f.natural == right;
                if !right {
                    let face = f.entity;
                    self.notes.push(Note::TurnedFace { face });
                }
            }
            self.drop_slit(fi, &between, work)?;
            parted.insert(fi);
        }
        Ok(parted)
    }

    /// Whether the sense of face `f`, on `sphere`, is right by the edges `between` its `rims`:
    /// every rim has them on its left, or every one on its right. `None` where neither is
    /// certain, or they are a seam of the sphere for the one side or the other
    /// ([`Self::seamed_at_poles`]).
    fn joined_on_sphere(
        &self,
        f: &FaceIn,
        sphere: &Sphere,
        rims: &[Loop],
        between: &BTreeSet<EdgeId>,
        winds: bool,
        work: &mut Work<'_>,
    ) -> Result<Option<bool>> {
        let centre = sphere.frame().origin();
        let rims = if outwards(f, sphere) {
            rims.to_vec()
        } else {
            turned(rims)
        };
        for (right, rims) in [(true, rims.clone()), (false, turned(&rims))] {
            if self.seamed_at_poles(sphere, &rims, between, winds) {
                return Ok(None);
            }
            let mut all = true;
            for l in &rims {
                let mut left = None;
                for &e in between {
                    work.charge(l.len())?;
                    left = self.left_of(l, e, centre);
                    if left.is_some() {
                        break;
                    }
                }
                all &= left == Some(true);
                if !all {
                    break;
                }
            }
            if all {
                return Ok(Some(right));
            }
        }
        Ok(None)
    }

    /// Whether a face on `sphere` with `rims` (about the outward normal) and the edges `between`
    /// them is bounded in uv as the file places the sphere. The poles say it: `u` is every angle
    /// at once at a pole, so a face that holds one must have it on its loop, where a collapsed
    /// edge spans the turn. Each pole must be at an end of one of the edges and off no rim's
    /// side, or off one rim's side alone (off two, the rims contradict each other). `false` too
    /// where a rim comes too near a pole, for nothing is known by this frame; and where no edge
    /// reaches a pole and one of the file's loops still `winds` round the axis with the edges in
    /// it: the face needs a seam of the sphere then, and they are none.
    fn seamed_at_poles(
        &self,
        sphere: &Sphere,
        rims: &[Loop],
        between: &BTreeSet<EdgeId>,
        winds: bool,
    ) -> bool {
        let centre = sphere.frame().origin();
        let up = sphere.frame().z().as_vec();
        let held: Option<Vec<[bool; 2]>> =
            rims.iter().map(|l| self.ends_held(l, centre, up)).collect();
        let Some(held) = held else {
            return false;
        };
        let reach = self.allowance();
        let reached = [1.0, -1.0].map(|way| {
            let pole = centre + up * (way * sphere.radius().mm());
            between
                .iter()
                .filter_map(|&e| self.edge_in(e))
                .flat_map(|e| e.ends)
                .filter_map(|v| self.point_of(v))
                .any(|p| (p - pole).length() <= reach)
        });
        if winds && reached == [false, false] {
            return false;
        }
        let off = |k: fn(&[bool; 2]) -> bool| held.iter().filter(|h| !k(h)).count();
        [off(|h| h[0]), off(|h| h[1])] == reached.map(|r| usize::from(!r))
    }

    /// As [`Self::joined_on_sphere`] for face `f` on a ring torus with the bounds `loops`. There
    /// a rim that winds round the ring has the face on one side only, so every rim must bound a
    /// patch. The edges are seams of the ring where the loops bound a region with them. Two rims
    /// or more, each run round the rest, say the side with the edges that join them; one alone is
    /// a patch turned over as well as it is the rest, and an edge off the patch tells them apart.
    fn joined_on_ring(
        &self,
        f: &FaceIn,
        loops: &[Loop],
        rims: &[Loop],
        between: &BTreeSet<EdgeId>,
        work: &mut Work<'_>,
    ) -> Result<Option<bool>> {
        let surface = &f.surface;
        for l in rims {
            if self
                .lift(l, surface, &[], work)
                .is_none_or(|x| x.turns != [0, 0])
            {
                return Ok(None);
            }
        }
        for right in [true, false] {
            let about = |loops: &[Loop]| {
                if f.natural == right {
                    loops.to_vec()
                } else {
                    turned(loops)
                }
            };
            let nat = about(rims);
            let mut patches = 0_usize;
            for l in &nat {
                patches += usize::from(
                    self.region(surface, core::slice::from_ref(l), work)? == Some(true),
                );
            }
            match self.region(surface, &about(loops), work)? {
                None => return Ok(None),
                Some(true) if patches < 2 => return Ok(None),
                Some(_) => {}
            }
            if self.all_clockwise(surface, &nat, work)?
                && (nat.len() > 1 || self.off_the_patch(surface, &nat, between, work)?)
            {
                return Ok(Some(right));
            }
        }
        Ok(None)
    }

    /// Whether the middle of one of the edges `between` lies off the patch the clockwise `rim`
    /// on `surface` encloses, and that of none in it.
    fn off_the_patch(
        &self,
        surface: &Surface,
        rim: &[Loop],
        between: &BTreeSet<EdgeId>,
        work: &mut Work<'_>,
    ) -> Result<bool> {
        let Some(hole) = self.written(surface, rim, work)? else {
            return Ok(false);
        };
        let mut off = false;
        for x in between.iter().filter_map(|&e| self.edge_in(e)) {
            let middle = x.curve.point(x.interval.mid());
            let Ok(at) = surface.invert(middle, None, None, work.budget, work.stop) else {
                continue;
            };
            match hole.contains_uv(at.into_foot().at) {
                Some(UvSide::Outside) => return Ok(false),
                side => off |= side == Some(UvSide::Inside),
            }
        }
        Ok(off)
    }
}
