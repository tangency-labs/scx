// Written for solidcorex. Apache-2.0.
//! What the faces beside a face say of the way round its loops run (the pin's `patch_beside`
//! and `kin_agree`, `assembly/seams.rs`, #20550, #25090, #34324, #35252).
//!
//! Two faces of a closed shell run an edge they share against each other. Where a face runs one
//! the same way as the face beside it, one of the two has its loop the wrong way round, and the
//! edge does not tell which: neither then settles the other's.
//!
//! The seam pass changes faces as it goes: it adds seams, splits bands and turns rims. What lies
//! beside a face is therefore read once, before it starts ([`Neighbours`]), with the rims it
//! would turn already turned ([`Assembler::turn_band_rims`], [`Assembler::read_neighbours`]). So
//! no answer depends on the order the faces are in.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, VertexId};
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Surface, Torus};

use super::apple::Spindle;
use super::borne::{Doubt, Trust};
use super::folded::rounding;
use super::outside::same_sphere;
use super::spline_outside::{ball_like, closed_spline};
use super::told::Told;
use super::{Work, poles, reversed, revolution, slit};
use crate::assemble::{Assembler, FaceIn, Result};
use crate::skeleton::ShellRole;

/// A face as the file has it, before the seam pass.
pub(super) struct Seen {
    pub(super) natural: bool,
    pub(super) shell: usize,
    pub(super) surface: Surface,
    pub(super) loops: Vec<Vec<(EdgeId, Sense)>>,
    /// The part of a spindle torus its spline is.
    spindle: Option<Spindle>,
}

/// The faces before the seam pass, by their index in the assembly's, and the faces each edge
/// bounds with the way each runs it.
#[derive(Default)]
pub(in crate::assemble) struct Neighbours {
    faces: Vec<Seen>,
    users: BTreeMap<EdgeId, Vec<(usize, Sense)>>,
    /// Of each face on a sphere, a torus or a revolution, whether its run of kin agrees with the
    /// faces beside it ([`Self::runs_of_kin`]).
    agree: BTreeMap<usize, bool>,
    /// The faces on spheres whose loops are right, settled by the run of faces on their sphere
    /// ([`Assembler::settle_sphere_runs`]) or by a face beside them on another surface
    /// ([`Assembler::rim_said`]).
    settled: BTreeSet<usize>,
    /// The walls whose two rims are proved right ([`Assembler::turn_band_rims`]).
    bands: Bands,
    /// The faces whose side the file contradicts itself about ([`Assembler::told_from_afar`]).
    open: BTreeSet<usize>,
    /// The faces whose side only a spline ball bears on, which tells nothing
    /// ([`Assembler::untold`]).
    untold: BTreeSet<usize>,
    /// What the faces beside them say of those that tell others ([`Assembler::standings`]).
    pub(super) trust: Trust,
}

/// Faces by index, each with the edges of the two rims round it that are proved to run the right
/// way round the band between them.
pub(super) type Bands = BTreeMap<usize, BTreeSet<EdgeId>>;

impl Neighbours {
    /// The neighbours of `faces`, two spheres being one within `reach`, the walls `bands` among
    /// them.
    pub(super) fn of(
        faces: &[FaceIn],
        spindles: &BTreeMap<u64, Spindle>,
        reach: f64,
        bands: Bands,
    ) -> Self {
        let mut users: BTreeMap<EdgeId, Vec<(usize, Sense)>> = BTreeMap::new();
        for (fi, f) in faces.iter().enumerate() {
            for &(e, s) in f.loops.iter().flatten() {
                users.entry(e).or_default().push((fi, s));
            }
        }
        let faces = faces
            .iter()
            .map(|f| Seen {
                natural: f.natural,
                shell: f.shell,
                surface: f.surface.clone(),
                loops: f.loops.clone(),
                spindle: spindles.get(&f.entity).copied(),
            })
            .collect();
        let mut out = Self {
            faces,
            users,
            agree: BTreeMap::new(),
            settled: BTreeSet::new(),
            bands,
            open: BTreeSet::new(),
            untold: BTreeSet::new(),
            trust: Trust::default(),
        };
        out.agree = out.runs_of_kin(reach);
        out
    }

    /// The faces of the plan's `k`th shell.
    pub(super) fn of_shell(&self, k: usize) -> impl Iterator<Item = &Seen> {
        self.faces.iter().filter(move |f| f.shell == k)
    }

    /// How many edges the faces have.
    pub(super) fn edges(&self) -> usize {
        self.users.len()
    }

    /// The faces that run an edge the same way as another of their shell.
    pub(super) fn contradicted(&self, work: &mut Work<'_>) -> Result<BTreeSet<usize>> {
        work.charge(self.edges())?;
        let shell = |k: usize| self.faces.get(k).map(|f| f.shell);
        Ok(self
            .users
            .values()
            .filter_map(|u| match u[..] {
                [(f, a), (g, b)] if f != g && a == b && shell(f) == shell(g) => Some([f, g]),
                _ => None,
            })
            .flatten()
            .collect())
    }

    pub(super) fn face(&self, fi: usize) -> Option<&Seen> {
        self.faces.get(fi)
    }

    /// Whether face `gi` runs edge `e`.
    fn shared(&self, gi: usize, e: EdgeId) -> bool {
        self.users
            .get(&e)
            .is_some_and(|u| u.iter().any(|&(k, _)| k == gi))
    }

    /// Whether face `fi`, on a sphere, has its side settled: its loops are right.
    pub(in crate::assemble) fn settled(&self, fi: usize) -> bool {
        self.settled.contains(&fi)
    }

    /// Whether face `fi` may be the outside of its loops though nothing proves it
    /// ([`Assembler::untold`]): it is not to be turned over.
    pub(in crate::assemble) fn is_untold(&self, fi: usize) -> bool {
        self.untold.contains(&fi)
    }

    /// Whether every edge of `rim` that bounds face `gi` is one of two rims of it proved right.
    pub(super) fn band_right(&self, gi: usize, rim: &BTreeSet<EdgeId>) -> bool {
        let (Some(right), Some(g)) = (self.bands.get(&gi), self.faces.get(gi)) else {
            return false;
        };
        let mut shared = g.loops.iter().flatten().filter(|(e, _)| rim.contains(e));
        shared.all(|(e, _)| right.contains(e))
    }

    /// Whether the file contradicts itself about which side of its rims face `fi` is, and nothing
    /// tells.
    pub(super) fn open(&self, fi: usize) -> bool {
        self.open.contains(&fi)
    }

    /// Two faces to name where face `fi` is [`Self::open`]: it, or else another open one, and a
    /// face beside that one that runs an edge of theirs the same way, as two faces of a closed
    /// shell do not. `fi` alone where the faces that do so lie further on.
    pub(super) fn clash(&self, fi: usize) -> (usize, Option<usize>) {
        let against = |of: usize| {
            let f = self.faces.get(of)?;
            f.loops.iter().flatten().find_map(|&(e, way)| {
                let users = self.users.get(&e)?;
                let same = |&&(gi, theirs): &&(usize, Sense)| gi != of && theirs == way;
                users.iter().find(same).map(|&(gi, _)| (of, Some(gi)))
            })
        };
        let mut open = core::iter::once(fi).chain(self.open.iter().copied());
        open.find_map(against).unwrap_or((fi, None))
    }

    /// The edges of the two rims of face `gi`, where it is a wall whose rims are proved right.
    pub(super) fn band(&self, gi: usize) -> Option<&BTreeSet<EdgeId>> {
        self.bands.get(&gi)
    }

    /// The other face at edge `e` of face `fi` and the way it runs it, where the two run it once
    /// each and no other face does.
    pub(super) fn across(&self, fi: usize, e: EdgeId) -> Option<(usize, Sense)> {
        match self.users.get(&e)?[..] {
            [(f, _), other] | [other, (f, _)] if f == fi && other.0 != fi => Some(other),
            _ => None,
        }
    }

    /// The faces sharing an edge with the uses `mine` of face `fi`, by index, each with whether
    /// it runs every edge it shares with them against them.
    pub(super) fn beside(&self, fi: usize, mine: &[(EdgeId, Sense)]) -> BTreeMap<usize, bool> {
        let mut out = BTreeMap::new();
        for &(e, way) in mine {
            for &(gi, theirs) in self.users.get(&e).into_iter().flatten() {
                if gi != fi {
                    *out.entry(gi).or_insert(true) &= theirs != way;
                }
            }
        }
        out
    }

    /// For each face on a sphere, a torus or a revolution, whether the faces of its kind
    /// ([`is_kin`]) reached from it face by face across the edges they share, itself among them,
    /// all agree with every face beside them: none runs an edge it shares with one of them the
    /// same way as that one (the pin's `kin_agree`, here asked once for each run of kin).
    ///
    /// Faces of one kind confirm each other's loops ([`Assembler::patch_beside`]). Where all of
    /// them have their loops the wrong way round they do so too, and it shows only where the run
    /// of them meets another kind: a rod bent through several torus faces, all the wrong way
    /// round, beside its flat ends. Then none of them confirms another.
    fn runs_of_kin(&self, reach: f64) -> BTreeMap<usize, bool> {
        let mut agree = BTreeMap::new();
        for (start, _) in self
            .faces
            .iter()
            .enumerate()
            .filter(|(_, f)| whole(&f.surface, f.spindle.as_ref(), reach))
        {
            if agree.contains_key(&start) {
                continue;
            }
            let (mut run, mut next, mut all) = (BTreeSet::from([start]), vec![start], true);
            while let Some(k) = next.pop() {
                let Some(face) = self.faces.get(k) else {
                    continue;
                };
                for (gi, against) in face.loops.iter().flat_map(|l| self.beside(k, l)) {
                    all &= against;
                    if self.faces.get(gi).is_some_and(|g| is_kin(face, g, reach)) && run.insert(gi)
                    {
                        next.push(gi);
                    }
                }
            }
            agree.extend(run.into_iter().map(|k| (k, all)));
        }
        agree
    }
}

/// Most parts of an edge [`Assembler::cross_soundly`] looks at.
const MAX_CROSSED: usize = 256;

/// The share of an edge [`Assembler::cross_soundly`] reads the material's side over.
const PLACE: f64 = 1.0 / 1024.0;

/// A face on a sphere or a ring torus, as a tube round its centre or its spine.
struct Rounded<'a> {
    surface: &'a Surface,
    /// Whether it looks out of its ball or ring.
    out: bool,
    /// The most its normal turns between a point of it and one the reach off, rounded up.
    off: f64,
}

impl<'a> Rounded<'a> {
    /// `None` for another surface, or one with no room for the reach: the normal of a torus turns
    /// fastest about its tube or, where its hole is the narrower, about the axis.
    fn of(face: &'a Seen, reach: f64) -> Option<Self> {
        let (sense, least) = match &face.surface {
            Surface::Sphere(s) => (s.sense(), Ivl::from(s.radius().mm())),
            Surface::Torus(t) => {
                let [major, minor] = [t.major(), t.minor()].map(|r| Ivl::from(r.mm()));
                let hole = major - minor;
                (
                    t.sense(),
                    Ivl::new(minor.lo.min(hole.lo), minor.hi.min(hole.hi)),
                )
            }
            _ => return None,
        };
        let room = least - Ivl::from(reach);
        (room.lo > 0.0).then(|| Self {
            surface: &face.surface,
            out: (sense == Sense::Forward) == face.natural,
            off: (Ivl::from(reach) / room).hi,
        })
    }

    /// The way the face looks at each point of `p`, on its surface or a hair off it.
    fn normal(&self, p: Point3<Ivl>) -> Option<Vec3<Ivl>> {
        let from = |o: Point3| p.to_vec() - o.to_vec().map(Ivl::from);
        let n = match self.surface {
            Surface::Sphere(s) => from(s.frame().origin()),
            Surface::Torus(t) => {
                let w = from(t.frame().origin());
                let z = t.frame().z().as_vec().map(Ivl::from);
                let radial = w - z * w.dot(z);
                w - radial.unit()? * Ivl::from(t.major().mm())
            }
            _ => return None,
        }
        .unit()?;
        Some(if self.out { n } else { -n })
    }
}

/// Whether `surface` is closed all round or may be: a sphere, a torus, a revolution, a
/// spline with two poles, or the part `spindle` of a spindle torus ([`Spindle::closed`]).
fn whole(surface: &Surface, spindle: Option<&Spindle>, reach: f64) -> bool {
    matches!(surface, Surface::Torus(_))
        || ball_like(surface)
        || revolution(surface).is_some()
        || spindle.is_some_and(|s| s.closed(reach))
}

/// Whether two faces are of one kind, on one sphere (within `reach`), on one part of
/// one spindle torus ([`one_part`]), or on tori, this one or another (two rings joined are each the
/// torus less the disc inside the other), and look the same way. The way a face looks is its surface's normal and its flag together: one surface may
/// be written twice with its normal turned, and the flag with it (the pin compares the flags
/// alone).
fn is_kin(a: &Seen, b: &Seen, reach: f64) -> bool {
    let normals = match (&a.surface, &b.surface) {
        (Surface::Sphere(s), Surface::Sphere(o)) if same_sphere(s, o, reach) => {
            s.sense() == o.sense()
        }
        (Surface::Torus(t), Surface::Torus(o)) => t.sense() == o.sense(),
        _ if one_part(a, b, reach) => true,
        _ => return false,
    };
    normals == (a.natural == b.natural)
}

/// Whether two faces are on the same closed part of one spindle torus as numbers.
fn one_part(a: &Seen, b: &Seen, reach: f64) -> bool {
    let (Some(p), Some(q)) = (&a.spindle, &b.spindle) else {
        return false;
    };
    p.closed(reach) && p.is(q, rounding(p.minor.mm().min(q.minor.mm())))
}

/// Whether one of `loops` runs an edge twice, a seam. A slit among other loops (PF3202: a bore
/// touching a floor along a line) runs out and back on its edges inside the face, and is none.
pub(super) fn has_seam(loops: &[Vec<(EdgeId, Sense)>]) -> bool {
    let mut seen = BTreeSet::new();
    loops
        .iter()
        .filter(|l| loops.len() == 1 || slit::slit_path(l).is_none())
        .flatten()
        .any(|&(e, _)| !seen.insert(e))
}

/// Whether two kin ([`is_kin`]) lie on one surface: spheres always, tori where every point of
/// either is within `reach` of the other, the bound rounded up. One torus is laid on the other by
/// moving its centre, turning its axis onto the other's or its opposite, whichever is nearer, and
/// changing its two radii. A turn moves a point by no more than its distance from the centre, the
/// larger torus's radii together at most, times the chord between the two axes.
pub(super) fn one_surface(a: &Surface, b: &Surface, reach: f64) -> bool {
    let (Surface::Torus(a), Surface::Torus(b)) = (a, b) else {
        return true;
    };
    let ring = |t: &Torus| (*t.frame(), t.major(), t.minor());
    one_ring(ring(a), ring(b), reach)
}

/// [`one_surface`] for two tori by their frames, major and minor radii, whatever part of either a
/// face is on.
pub(super) fn one_ring(
    (a, major_a, minor_a): (Frame, Length, Length),
    (b, major_b, minor_b): (Frame, Length, Length),
    reach: f64,
) -> bool {
    let [major_a, minor_a, major_b, minor_b] =
        [major_a, minor_a, major_b, minor_b].map(|r| Ivl::from(r.mm()));
    let centre = |f: &Frame| f.origin().to_vec().map(Ivl::from);
    let axis = |f: &Frame| f.z().as_vec().map(Ivl::from);
    let (za, zb) = (axis(&a), axis(&b));
    let chord = (za - zb).norm().hi.min((za + zb).norm().hi);
    let wide = |major: Ivl, minor: Ivl| major.mag() + minor.hi;
    let size = wide(major_a, minor_a).max(wide(major_b, minor_b)).next_up();
    let off = (centre(&a) - centre(&b)).norm()
        + Ivl::from(chord) * Ivl::from(size)
        + Ivl::from((major_a - major_b).mag())
        + Ivl::from((minor_a - minor_b).mag());
    off.hi <= reach
}

impl Assembler<'_> {
    /// Reads what lies beside each face for the seam pass, where the body has a face on a
    /// surface that may be closed all round. First a loop that joins the rims of its face is taken
    /// apart ([`Self::part_joined_rims`]), and each run of faces on one sphere is read as its areas
    /// allow ([`Self::settle_sphere_runs`]). Then every rim a face beside it, or the face's own other rim, says
    /// is written the wrong way round is turned: it then says what it should to the faces beside
    /// it, wherever they are in the order.
    ///
    /// Where a run of kin disagrees with a face beside it the file contradicts itself, and none of
    /// the run is taken as the outside of its loops for its kin. One of them whose loops run
    /// clockwise has then the way round its `same_sense` does not, and is turned over when it is
    /// written, whether or not the file marks its bound as the outer one (the pin turns it either
    /// way).
    ///
    /// `bands` are the walls [`Self::turn_band_rims`] found right.
    pub(super) fn read_neighbours(&mut self, bands: Bands, work: &mut Work<'_>) -> Result<()> {
        if !self.may_ask() {
            return Ok(());
        }
        let reach = self.allowance();
        let mut settled = self.part_joined_rims(work)?;
        self.neighbours = Neighbours::of(&self.faces, &self.spindles, reach, bands);
        let runs = self.settle_sphere_runs();
        if !runs.is_empty() {
            let bands = core::mem::take(&mut self.neighbours.bands);
            self.neighbours = Neighbours::of(&self.faces, &self.spindles, reach, bands);
        }
        settled.extend(runs);
        self.neighbours.settled.clone_from(&settled);
        self.neighbours.trust = self.standings(work)?;
        // Whether a rim is turned is told by planes, cylinders and cones alone, and only rims on
        // other surfaces are: no turn bears on another. Those the faces beside them do not tell
        // are told by the next ones that do, as the file has them all.
        let Told {
            wrong: mut told,
            by: teller,
            mut open,
            mut resting,
        } = self.told_from_afar(work)?;
        for fi in 0..self.faces.len() {
            work.charge(1)?;
            let said = self.rim_said(fi, work)?;
            if let Some(gi) = said.refused {
                return Err(self.contradicted(fi, gi));
            }
            if let Some(wrong) = said.wrong {
                let ball = self.faces.get(fi).is_some_and(|f| ball_like(&f.surface));
                // Whether it rests on what the faces beside it say alone.
                let mut alone = true;
                match (told.insert(fi, wrong), said.by) {
                    // Those further off read the rim against the face beside it.
                    (Some(afar), Some(gi)) if ball && afar != wrong => {
                        let gi = teller.get(&fi).copied().unwrap_or(gi);
                        return Err(self.contradicted(fi, gi));
                    }
                    // They bear out a flat that contradicts itself, as far as they are sure.
                    (Some(_), _) => alone = said.doubts.iter().all(|d| d.turned.is_some()),
                    _ => {}
                }
                if alone {
                    resting.own(fi, said.doubts);
                }
                open.remove(&fi);
            }
        }
        let witnesses = self.witnesses(work)?;
        work.charge(self.faces.len())?;
        for (fi, f) in self.faces.iter().enumerate() {
            // One nothing tells is as written.
            let wrong = told.get(&fi).copied();
            if wrong.is_none() && !self.capped(fi, f) {
                continue;
            }
            if let Some(beside) = witnesses.against(fi, wrong.unwrap_or(false)) {
                let turned = None;
                resting.or_on(fi, Doubt { beside, turned });
            }
        }
        let mut turned = false;
        for (fi, wrong) in told {
            turned |= wrong && self.turn_rim(fi);
            if self.faces.get(fi).is_some_and(|f| ball_like(&f.surface)) {
                settled.insert(fi);
            }
        }
        self.bear(resting, work)?;
        if turned {
            let bands = core::mem::take(&mut self.neighbours.bands);
            let trust = core::mem::take(&mut self.neighbours.trust);
            self.neighbours = Neighbours::of(&self.faces, &self.spindles, reach, bands);
            self.neighbours.trust = trust;
            // Read of the rims as the file has them.
            work.forget();
        }
        self.neighbours.settled = settled;
        self.neighbours.untold = self.untold(work)?;
        self.neighbours.open = open;
        Ok(())
    }

    /// [`whole`] for the surface of `f`.
    fn may_be_whole(&self, f: &FaceIn) -> bool {
        let spindle = self.spindles.get(&f.entity);
        whole(&f.surface, spindle, self.allowance())
    }

    /// The faces on balls, one of the two at a rim on a spline, that every face beside them agrees
    /// with and none proves right or wrong. Two exact balls that meet are proved to cross
    /// ([`Self::cross_soundly`]); a spline's normals are not asked. Turned over for running
    /// clockwise, such a face came in as the cap in its rim: two balls joined read as one scooped
    /// out by the other, or as the lens in both.
    fn untold(&self, work: &mut Work<'_>) -> Result<BTreeSet<usize>> {
        let mut out = BTreeSet::new();
        for (fi, f) in self.faces.iter().enumerate() {
            if !ball_like(&f.surface) || self.neighbours.settled(fi) {
                continue;
            }
            let mut beside = BTreeMap::new();
            for l in &f.loops {
                beside.extend(self.neighbours.beside(fi, l));
            }
            let on_spline = |gi: &usize| {
                let g = self.neighbours.face(*gi);
                g.is_some_and(|g| closed_spline(&g.surface))
            };
            if beside.is_empty()
                || beside.values().any(|&against| !against)
                || !(closed_spline(&f.surface) || beside.keys().any(on_spline))
            {
                continue;
            }
            let rim: BTreeSet<EdgeId> = f.loops.iter().flatten().map(|&(e, _)| e).collect();
            let mut told = false;
            for &gi in beside.keys() {
                told = told || self.runs_right(gi, &rim, work)?.is_some();
            }
            if !told {
                out.insert(fi);
            }
        }
        Ok(out)
    }

    /// Whether a face of the body may ask the faces beside it for its side: one on a surface that
    /// may be closed all round.
    fn may_ask(&self) -> bool {
        self.faces
            .iter()
            .any(|f| !f.loops.is_empty() && self.may_be_whole(f))
    }

    /// [`Self::turn_band_rim`] on every face of two rims or more with no seam, on a surface that
    /// closes one way, where the body has a face that asks the faces beside it. A wall with one
    /// rim written backwards settles nothing for them ([`Self::runs_right`]); turned, it does.
    ///
    /// Gives the walls it turned a rim of, and those beside a face that asks whose rims were right
    /// as written ([`Self::rims_face_each_other`]): each tells such a face its side, whatever
    /// surface it is on. So no body is read for a turned rim that has the face beside it wrong.
    ///
    /// # Errors
    ///
    /// Those of [`Self::turn_band_rim`].
    pub(super) fn turn_band_rims(&mut self, work: &mut Work<'_>) -> Result<Bands> {
        let mut bands = Bands::new();
        if !self.may_ask() {
            return Ok(bands);
        }
        let asking: BTreeSet<EdgeId> = self
            .faces
            .iter()
            .filter(|f| self.may_be_whole(f))
            .flat_map(|f| f.loops.iter().flatten().map(|&(e, _)| e))
            .collect();
        for fi in 0..self.faces.len() {
            let Some(f) = self.faces.get(fi) else {
                continue;
            };
            let domain = f.surface.domain();
            let closes_one_way = domain.u.period().is_some() != domain.v.period().is_some();
            if !closes_one_way || f.loops.len() < 2 || has_seam(&f.loops) {
                continue;
            }
            let ps = poles(&f.surface);
            // perf: these loops are lifted again when the face gets its seam.
            let lifted: Option<Vec<_>> = f
                .loops
                .iter()
                .map(|l| {
                    if f.natural {
                        self.lift(l, &f.surface, &ps, work)
                    } else {
                        self.lift(&reversed(l), &f.surface, &ps, work)
                    }
                })
                .collect();
            let Some(lifted) = lifted else {
                continue;
            };
            let asked = f.loops.iter().flatten().any(|(e, _)| asking.contains(e));
            let winding: Vec<usize> = lifted
                .iter()
                .enumerate()
                .filter_map(|(i, l)| (l.turns != [0, 0]).then_some(i))
                .collect();
            let rims: BTreeSet<EdgeId> = winding
                .iter()
                .filter_map(|&i| f.loops.get(i))
                .flatten()
                .map(|&(e, _)| e)
                .collect();
            if self.turn_band_rim(fi, &lifted, &winding, work)?
                || (asked && self.rims_face_each_other(fi, &lifted, &winding, work)?)
            {
                bands.insert(fi, rims);
            }
        }
        Ok(bands)
    }

    /// The faces sharing an edge with `mine`, one loop of face `fi` or all of them, settle the
    /// way round it runs (the pin's `patch_beside`). None of them may run an edge the same way as
    /// `mine` does: the two then disagree about which side of the edge each lies on, one of them
    /// is wrong, and nothing is settled. A tube bent through two torus faces, one of them the
    /// wrong way round, would come in with that one as the rest of its torus. Where none does, it
    /// is settled by
    ///
    /// - a face of its own kind ([`is_kin`]), where the whole run of them agrees with the faces
    ///   beside it ([`Neighbours::runs_of_kin`]); or
    /// - a face whose own loops tell that they run the right way round ([`Self::runs_right`]); or
    /// - a face on another sphere or ring, where both runs of kin agree with the faces beside
    ///   them. Such a face is a patch or the rest of its own surface as this one is: two balls
    ///   joined are each a ball less the cap inside the other, one scooped out of the other is
    ///   that cap. A loop that alone were wrong would run the edge the other way. The two must
    ///   cross ([`Self::cross_soundly`]): one tangent along the edge may be this face's own sphere,
    ///   written a hair off.
    ///
    /// The void shells the reader leaves out are gone before the assembly
    /// (`without_flat_voids`), so every face here counts, as the pin's faces of its shells do.
    pub(super) fn patch_beside(
        &self,
        fi: usize,
        mine: &[(EdgeId, Sense)],
        work: &mut Work<'_>,
    ) -> Result<bool> {
        let Some(own) = self.neighbours.face(fi) else {
            return Ok(false);
        };
        let beside = self.neighbours.beside(fi, mine);
        if beside.values().any(|&against| !against) {
            return Ok(false);
        }
        let kin = |gi: &usize| {
            self.neighbours
                .face(*gi)
                .is_some_and(|g| is_kin(own, g, self.allowance()))
        };
        if self.neighbours.agree.get(&fi) == Some(&true) && beside.keys().any(kin) {
            return Ok(true);
        }
        let rim: BTreeSet<EdgeId> = mine.iter().map(|&(e, _)| e).collect();
        let agrees = |k: &usize| self.neighbours.agree.get(k) == Some(&true);
        let other = |gi: &usize| {
            agrees(&fi)
                && agrees(gi)
                && self
                    .neighbours
                    .face(*gi)
                    .is_some_and(|g| match (&own.surface, &g.surface) {
                        (Surface::Sphere(a), Surface::Sphere(b)) => {
                            !same_sphere(a, b, self.allowance())
                        }
                        (Surface::Sphere(_), Surface::Torus(_))
                        | (Surface::Torus(_), Surface::Sphere(_)) => true,
                        (a @ Surface::Torus(_), b @ Surface::Torus(_)) => {
                            !one_surface(a, b, self.allowance())
                        }
                        _ => false,
                    })
        };
        for gi in beside.keys() {
            if self.runs_right(*gi, &rim, work)? == Some(true)
                || other(gi) && self.cross_soundly(fi, *gi, mine, work)?
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether faces `fi` and `gi`, each on a sphere or a torus, are proved to cross all along every
    /// edge of `mine` they share, as two faces of a body do.
    ///
    /// They do not where they are tangent within what the file may have meant so: an edge an
    /// allowance off a surface turns its normal by the allowance over the surface's smallest
    /// radius of curvature ([`Rounded`]), and each of the two may be as far off on its own.
    ///
    /// Nor do they where the shell is inside out there. Two balls that cross bound the two joined,
    /// the lens in both, or one less the other. Face `fi` looking into its ball, `gi` out of its
    /// own and the material all round the edge are the last with every face turned over, or the
    /// lens with the wrong sense on `fi`. Which side the material is on is the same all along an
    /// edge the two cross on, so it is read at one place.
    fn cross_soundly(
        &self,
        fi: usize,
        gi: usize,
        mine: &[(EdgeId, Sense)],
        work: &mut Work<'_>,
    ) -> Result<bool> {
        let Some([f, g]) = self
            .neighbours
            .face(fi)
            .zip(self.neighbours.face(gi))
            .map(<[_; 2]>::from)
        else {
            return Ok(false);
        };
        let reach = self.allowance();
        let (Some(a), Some(b), Some(shell)) = (
            Rounded::of(f, reach),
            Rounded::of(g, reach),
            self.shells.get(f.shell),
        ) else {
            return Ok(false);
        };
        // Round a void, or in a shell the file turns, the faces look into what they enclose.
        let outer = (shell.role != ShellRole::Void) != shell.reversed;
        let least = (Ivl::from(a.off) + Ivl::from(b.off)).hi;
        let mut any = false;
        for &(e, way) in mine {
            if !self.neighbours.shared(gi, e) {
                continue;
            }
            let Some(x) = self.edge_in(e) else {
                return Ok(false);
            };
            let across = |lo: f64, hi: f64| {
                let p = x.curve.enclose_over(lo, hi);
                Some(b.normal(p)?.cross(a.normal(p)?))
            };
            let mut parts = vec![(x.interval.min(), x.interval.max())];
            let mut looked = 0_usize;
            while let Some((lo, hi)) = parts.pop() {
                looked += 1;
                work.charge(1)?;
                if across(lo, hi).is_some_and(|n| n.norm().lo > least) {
                    continue;
                }
                let mid = 0.5 * (lo + hi);
                if looked >= MAX_CROSSED || !(lo < mid && mid < hi) {
                    return Ok(false);
                }
                parts.extend([(mid, hi), (lo, mid)]);
            }
            let lo = x.interval.mid();
            let hi = lo + x.interval.length() * PLACE;
            let Some(n) = across(lo, hi) else {
                return Ok(false);
            };
            let [along] = x.curve.enclose_jet_over(lo, hi).d;
            // `f` lies left of the edge: the material is all round it where this is positive.
            let hollow = n.dot(along) * Ivl::from(way.sign());
            let round = if hollow.lo > 0.0 {
                true
            } else if hollow.hi < 0.0 {
                false
            } else {
                return Ok(false);
            };
            if a.out != outer && b.out == outer && round == outer {
                return Ok(false);
            }
            any = true;
        }
        Ok(any)
    }

    /// The faces sharing an edge with `mine` of face `fi` that are its kin on one and the same
    /// surface, each with its loops about the natural normal.
    pub(super) fn kin_on_surface(&self, fi: usize, mine: &[(EdgeId, Sense)]) -> Vec<Seen> {
        let reach = self.allowance();
        let Some(own) = self.neighbours.face(fi) else {
            return Vec::new();
        };
        self.neighbours
            .beside(fi, mine)
            .keys()
            .filter_map(|&gi| self.neighbours.face(gi))
            .filter(|g| is_kin(own, g, reach) && one_surface(&own.surface, &g.surface, reach))
            .map(|g| Seen {
                natural: true,
                shell: g.shell,
                surface: g.surface.clone(),
                spindle: g.spindle,
                loops: if g.natural {
                    g.loops.clone()
                } else {
                    g.loops.iter().map(|l| reversed(l)).collect()
                },
            })
            .collect()
    }

    /// Whether every point bound of face `fi` is a vertex of its loops.
    pub(super) fn points_on_loops(&self, f: &FaceIn) -> bool {
        let ends: BTreeSet<VertexId> = f
            .loops
            .iter()
            .flatten()
            .filter_map(|&(e, _)| self.edge_in(e))
            .flat_map(|x| x.ends)
            .collect();
        f.points.iter().all(|v| ends.contains(v))
    }
}

#[cfg(test)]
mod tests {
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};

    use super::*;

    /// Two tori are one where the bound on how far apart their points lie is within the reach,
    /// whichever is asked first. With axes `t` apart the bound is the chord, `2 sin(t / 2)`, times
    /// the larger torus's radii together; with axes the opposite way it is the same.
    #[test]
    fn two_tori_are_one_within_the_reach_whichever_is_first() {
        let torus = |at: f64, lean: f64, turned: bool, major: f64, minor: f64| {
            let z =
                Vec3::new(lean, 0.0, (1.0 - lean * lean).sqrt()) * if turned { -1.0 } else { 1.0 };
            let frame = Frame::new(Point3::new(at, 0.0, 0.0), z, Vec3::Y).unwrap();
            let [major, minor] = [major, minor].map(Length::from_mm);
            Surface::Torus(Torus::new(frame, major, minor, Sense::Forward).unwrap())
        };
        let one = torus(0.0, 0.0, false, 30.0, 8.0);
        let reach = 1e-5;
        for (other, want) in [
            (torus(0.0, 0.0, false, 30.0, 8.0), true),
            (torus(0.0, 0.0, true, 30.0, 8.0), true),
            (torus(0.9e-5, 0.0, false, 30.0, 8.0), true),
            (torus(1.1e-5, 0.0, false, 30.0, 8.0), false),
            // 38 mm from the centre: 2.6e-7 puts a point 0.99e-5 off, 2.7e-7 1.03e-5.
            (torus(0.0, 2.6e-7, true, 30.0, 8.0), true),
            (torus(0.0, 2.7e-7, false, 30.0, 8.0), false),
            (torus(0.0, 0.0, false, 30.000_006, 8.000_006), false),
            (torus(0.5e-5, 0.0, false, 30.000_002, 8.000_002), true),
        ] {
            assert_eq!(one_surface(&one, &other, reach), want, "{other:?}");
            assert_eq!(
                one_surface(&other, &one, reach),
                want,
                "{other:?}, asked first"
            );
        }
        let (small, large) = (
            torus(0.0, 0.0, false, 3.0, 1.0),
            torus(0.0, 0.1, false, 6.0, 2.0),
        );
        // Bound: 0.1 rad's chord times 8, and 3 and 1: 4.80; by the small one's radii 4.40.
        for (reach, want) in [(4.6, false), (4.9, true)] {
            assert_eq!(one_surface(&small, &large, reach), want, "{reach}");
            assert_eq!(
                one_surface(&large, &small, reach),
                want,
                "{reach}, large first"
            );
        }
    }
}
