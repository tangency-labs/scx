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
//! would turn already turned ([`Assembler::read_neighbours`]). So no answer depends on the order
//! the faces are in.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, VertexId};
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_surface::{Surface, Torus};

use super::outside::same_sphere;
use super::{Work, poles, reversed, revolution, slit};
use crate::assemble::{Assembler, FaceIn};

/// A face as the file has it, before the seam pass.
pub(super) struct Seen {
    pub(super) natural: bool,
    pub(super) shell: usize,
    pub(super) surface: Surface,
    pub(super) loops: Vec<Vec<(EdgeId, Sense)>>,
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
    /// ([`Assembler::rim_contradicted`]).
    settled: BTreeSet<usize>,
}

impl Neighbours {
    /// The neighbours of `faces`, two spheres being one within `reach`.
    fn of(faces: &[FaceIn], reach: f64) -> Self {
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
            })
            .collect();
        let mut out = Self {
            faces,
            users,
            agree: BTreeMap::new(),
            settled: BTreeSet::new(),
        };
        out.agree = out.runs_of_kin(reach);
        out
    }

    pub(super) fn face(&self, fi: usize) -> Option<&Seen> {
        self.faces.get(fi)
    }

    /// Whether face `fi`, on a sphere, has its side settled: its loops are right.
    pub(in crate::assemble) fn settled(&self, fi: usize) -> bool {
        self.settled.contains(&fi)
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
            .filter(|(_, f)| whole(&f.surface))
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

/// Whether `surface` is closed all round or may be: a sphere, a torus or a revolution.
fn whole(surface: &Surface) -> bool {
    matches!(surface, Surface::Sphere(_) | Surface::Torus(_)) || revolution(surface).is_some()
}

/// Whether two faces are of one kind, on one sphere (within `reach`) or on tori, this one or
/// another (two rings joined are each the torus less the disc inside the other), and look the
/// same way. The way a face looks is its surface's normal and its flag together: one surface may
/// be written twice with its normal turned, and the flag with it (the pin compares the flags
/// alone).
fn is_kin(a: &Seen, b: &Seen, reach: f64) -> bool {
    let normals = match (&a.surface, &b.surface) {
        (Surface::Sphere(s), Surface::Sphere(o)) if same_sphere(s, o, reach) => {
            s.sense() == o.sense()
        }
        (Surface::Torus(t), Surface::Torus(o)) => t.sense() == o.sense(),
        _ => return false,
    };
    normals == (a.natural == b.natural)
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
fn one_surface(a: &Surface, b: &Surface, reach: f64) -> bool {
    let (Surface::Torus(a), Surface::Torus(b)) = (a, b) else {
        return true;
    };
    let radii = |t: &Torus| [t.major(), t.minor()].map(|r| Ivl::from(r.mm()));
    let ([major_a, minor_a], [major_b, minor_b]) = (radii(a), radii(b));
    let centre = |t: &Torus| t.frame().origin().to_vec().map(Ivl::from);
    let axis = |t: &Torus| t.frame().z().as_vec().map(Ivl::from);
    let (za, zb) = (axis(a), axis(b));
    let chord = (za - zb).norm().hi.min((za + zb).norm().hi);
    let size = (major_a + minor_a).hi.max((major_b + minor_b).hi);
    let off = (centre(a) - centre(b)).norm()
        + Ivl::from(chord) * Ivl::from(size)
        + Ivl::from((major_a - major_b).mag())
        + Ivl::from((minor_a - minor_b).mag());
    off.hi <= reach
}

impl Assembler<'_> {
    /// Reads what lies beside each face for the seam pass, where the body has a face on a
    /// surface that may be closed all round. First each run of faces on one sphere is read as its
    /// areas allow ([`Self::settle_sphere_runs`]). Then every rim a face beside it, or the face's own other rim, says
    /// is written the wrong way round is turned: it then says what it should to the faces beside
    /// it, wherever they are in the order.
    ///
    /// Where a run of kin disagrees with a face beside it the file contradicts itself, and none of
    /// the run is taken as the outside of its loops for its kin. One of them whose loops run
    /// clockwise has then the way round its `same_sense` does not, and is turned over when it is
    /// written, whether or not the file marks its bound as the outer one (the pin turns it either
    /// way).
    pub(super) fn read_neighbours(&mut self, work: &mut Work<'_>) {
        let closed = |f: &FaceIn| !f.loops.is_empty() && whole(&f.surface);
        if !self.faces.iter().any(closed) {
            return;
        }
        let reach = self.allowance();
        self.turn_cone_rims(work);
        self.neighbours = Neighbours::of(&self.faces, reach);
        let mut settled = self.settle_sphere_runs();
        if !settled.is_empty() {
            self.neighbours = Neighbours::of(&self.faces, reach);
            self.neighbours.settled.clone_from(&settled);
        }
        // Whether a rim is turned is told by planes, cylinders and cones alone, and only rims on
        // other surfaces are: no turn bears on another.
        let told: Vec<(usize, bool)> = (0..self.faces.len())
            .filter_map(|fi| Some((fi, self.rim_contradicted(fi)?)))
            .collect();
        let mut turned = false;
        for (fi, wrong) in told {
            if wrong {
                self.turn_rim(fi);
                turned = true;
            }
            if matches!(
                self.faces.get(fi).map(|f| &f.surface),
                Some(Surface::Sphere(_))
            ) {
                settled.insert(fi);
            }
        }
        if turned {
            self.neighbours = Neighbours::of(&self.faces, reach);
        }
        self.neighbours.settled = settled;
    }

    /// [`Self::turn_cone_rim`] on every cone face of two rims or more with no seam.
    fn turn_cone_rims(&mut self, work: &mut Work<'_>) {
        for fi in 0..self.faces.len() {
            let Some(f) = self.faces.get(fi) else {
                continue;
            };
            if !matches!(f.surface, Surface::Cone(_)) || f.loops.len() < 2 || has_seam(&f.loops) {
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
            let winding: Vec<usize> = lifted
                .iter()
                .enumerate()
                .filter_map(|(i, l)| (l.turns != [0, 0]).then_some(i))
                .collect();
            self.turn_cone_rim(fi, &lifted, &winding);
        }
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
    /// - a face whose own loops tell that they run the right way round ([`Self::runs_right`]).
    ///
    /// The void shells the reader leaves out are gone before the assembly
    /// (`without_flat_voids`), so every face here counts, as the pin's faces of its shells do.
    pub(super) fn patch_beside(&self, fi: usize, mine: &[(EdgeId, Sense)]) -> bool {
        let Some(own) = self.neighbours.face(fi) else {
            return false;
        };
        let beside = self.neighbours.beside(fi, mine);
        if beside.values().any(|&against| !against) {
            return false;
        }
        let kin = |gi: &usize| {
            self.neighbours
                .face(*gi)
                .is_some_and(|g| is_kin(own, g, self.allowance()))
        };
        if self.neighbours.agree.get(&fi) == Some(&true) && beside.keys().any(kin) {
            return true;
        }
        let rim: BTreeSet<EdgeId> = mine.iter().map(|&(e, _)| e).collect();
        beside
            .keys()
            .any(|&gi| self.runs_right(gi, &rim) == Some(true))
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
