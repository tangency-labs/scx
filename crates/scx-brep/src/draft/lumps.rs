// Written for solidcorex. Apache-2.0.
//! A solid's shell that an edit left in pieces, made one lump per piece: [`Draft::split_lumps`];
//! a sheet's, one shell per piece: [`Draft::split_sheets`].
//!
//! An edit that closes a gap may close it in two places that share nothing: a planar cap on
//! each of a round's two rims (the pin's `PlanarCap` rebuild, `blend/feature_executive.rs`)
//! leaves the block below the round and the boss above it apart. The faces still name the
//! one material shell and the one void shell they had, which the finish check refuses as a
//! shell in pieces. The pin's B-rep takes the pieces as they come (its record numbers shells
//! by connected faces); here each piece after the first gets its own solid region, material
//! shell and void shell.
//!
//! - **Pieces** are the faces of one material shell joined through shared vertices, as the
//!   finish check joins them ([`crate::check`]).
//! - **The void side** of a piece's faces must be one shell, of a non-solid region, holding
//!   no faces of the piece on its material side; the new void shell bounds that same region.
//!   A piece that sits in the other's cavity would need its void shell in the cavity's
//!   region, which faces alone don't show: an edit that splits a lump never puts one piece
//!   inside another, since they were one connected boundary before.
//! - A shell with wires or lone vertices, or whose void sides are not one shell, is left as
//!   it is (the finish check names it).

use core::convert::Infallible;
use std::collections::BTreeMap;

use scx_base::union_find;

use crate::draft::Draft;
use crate::error::TableFull;
use crate::id::{FaceId, ShellId, VertexId};
use crate::record::ShellRecord;

impl Draft {
    /// Gives each piece of a solid's material shell after the first its own solid region,
    /// material shell and void shell (the module's rules). Returns how many lumps were added.
    ///
    /// # Errors
    ///
    /// [`TableFull`] when the region or shell ids have run out.
    pub fn split_lumps(&mut self) -> Result<usize, TableFull> {
        self.split_lumps_by(|_| Ok(()), |full| full)
    }

    /// [`Draft::split_lumps`] for a caller that pays for it or may stop it: `charge` is told before each
    /// step what it comes to, the face slots gone over, the uses read, the sort of their vertices and the
    /// faces written. `full` makes the caller's error of a full table.
    ///
    /// # Errors
    ///
    /// The one `charge` gives, which ends the split: some pieces may then have shells of their own and
    /// others not, and the draft is not to be finished. `full`'s when the region or shell ids have run
    /// out.
    pub fn split_lumps_by<E>(
        &mut self,
        mut charge: impl FnMut(u64) -> Result<(), E>,
        full: impl Fn(TableFull) -> E,
    ) -> Result<usize, E> {
        charge(self.t.faces.slots() as u64)?;
        // the faces of each shell side, and where each face's side is material
        let mut sides: BTreeMap<ShellId, Vec<(FaceId, usize)>> = BTreeMap::new();
        for (id, face) in self.t.faces.iter() {
            for (k, &s) in face.sides.iter().enumerate() {
                sides.entry(s).or_default().push((id, k));
            }
        }
        let mut added = 0;
        for (shell, faces) in sides {
            let Some(rec) = self.t.shells.get(shell) else {
                continue;
            };
            let solid = self.t.regions.get(rec.region).is_some_and(|r| r.solid);
            if !solid || !rec.wires.is_empty() || !rec.lone_vertices.is_empty() {
                continue;
            }
            let pieces = self.pieces_by(&faces, &mut charge)?;
            if pieces.len() < 2 {
                continue;
            }
            charge(2 * faces.len() as u64)?;
            // every piece's void sides: one shell, of a space, not this one
            let void_of = |d: &Self, piece: &[(FaceId, usize)]| -> Option<ShellId> {
                let mut void = None;
                for &(f, k) in piece {
                    let s = *d.t.faces.get(f)?.sides.get(1 - k)?;
                    if s == shell || void.is_some_and(|v| v != s) {
                        return None;
                    }
                    void = Some(s);
                }
                let v = void?;
                let region = d.t.shells.get(v)?.region;
                (!d.t.regions.get(region)?.solid).then_some(v)
            };
            let Some(voids) = pieces
                .iter()
                .map(|p| void_of(self, p))
                .collect::<Option<Vec<ShellId>>>()
            else {
                continue;
            };
            for (piece, void) in pieces.iter().zip(voids).skip(1) {
                let space = self
                    .t
                    .shells
                    .get(void)
                    .map_or(crate::id::RegionId::OUTSIDE, |s| s.region);
                let region = self.add_region(true).map_err(&full)?;
                let mat = (self.add_shell(ShellRecord::new(region))).map_err(&full)?;
                let new_void = (self.add_shell(ShellRecord::new(space))).map_err(&full)?;
                for &(f, k) in piece {
                    if let Some(rec) = self.face_mut(f) {
                        if let Some(s) = rec.sides.get_mut(k) {
                            *s = mat;
                        }
                        if let Some(s) = rec.sides.get_mut(1 - k) {
                            *s = new_void;
                        }
                    }
                }
                added += 1;
            }
        }
        Ok(added)
    }

    /// Gives each piece of an open shell after the first a shell of its own in the same
    /// region: a sheet's faces that share no vertex are several sheets, and a shell is
    /// connected ([`crate::StructureCause::ShellNotConnected`]). Every face stays where it is,
    /// with the same shell on both sides. Returns how many shells were added.
    ///
    /// Only a piece whose faces all have the shell on both sides is moved: the others bound a
    /// region together with their shell's other faces, and a shell in pieces there is left for
    /// the finish check to name. A shell with wires or lone vertices is left as it is too.
    ///
    /// # Errors
    ///
    /// [`TableFull`] when the shell ids have run out.
    pub fn split_sheets(&mut self) -> Result<usize, TableFull> {
        let mut sides: BTreeMap<ShellId, Vec<(FaceId, usize)>> = BTreeMap::new();
        for (id, face) in self.t.faces.iter() {
            for (k, &s) in face.sides.iter().enumerate() {
                sides.entry(s).or_default().push((id, k));
            }
        }
        let mut added = 0;
        for (shell, faces) in sides {
            let Some(rec) = self.t.shells.get(shell) else {
                continue;
            };
            let region = rec.region;
            if !rec.wires.is_empty() || !rec.lone_vertices.is_empty() {
                continue;
            }
            for piece in self.pieces(&faces).into_iter().skip(1) {
                let sheet = |&(f, _): &(FaceId, usize)| {
                    self.t.faces.get(f).is_some_and(|r| r.sides == [shell; 2])
                };
                if !piece.iter().all(sheet) {
                    continue;
                }
                let own = self.add_shell(ShellRecord::new(region))?;
                for &(f, _) in &piece {
                    if let Some(rec) = self.face_mut(f) {
                        rec.sides = [own; 2];
                    }
                }
                added += 1;
            }
        }
        Ok(added)
    }

    /// `faces` (each with its side on the shell) in pieces joined through shared vertices,
    /// each piece in face order, the pieces by their first face.
    fn pieces(&self, faces: &[(FaceId, usize)]) -> Vec<Vec<(FaceId, usize)>> {
        match self.pieces_by(faces, &mut |_| Ok::<_, Infallible>(())) {
            Ok(pieces) => pieces,
            Err(never) => match never {},
        }
    }

    /// [`Draft::pieces`], `charge` told before each face how many uses it has, and before the sort of the
    /// vertices how many there are, times the halvings of that.
    fn pieces_by<E>(
        &self,
        faces: &[(FaceId, usize)],
        charge: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Vec<Vec<(FaceId, usize)>>, E> {
        let mut parent: Vec<usize> = (0..faces.len()).collect();
        let mut at: Vec<(VertexId, usize)> = Vec::new();
        for (i, &(f, _)) in faces.iter().enumerate() {
            let Some(face) = self.t.faces.get(f) else {
                continue;
            };
            charge(1 + face.loops.len() as u64)?;
            charge(face.loops.iter().map(|l| l.uses.len() as u64).sum())?;
            for u in face.loops.iter().flat_map(|l| &l.uses) {
                if let Some(e) = self.t.edges.get(u.edge) {
                    at.extend(e.ends.iter().map(|&v| (v, i)));
                }
            }
        }
        let n = at.len() as u64;
        charge(n * u64::from(1 + n.checked_ilog2().unwrap_or(0)))?;
        at.sort_unstable();
        for w in at.windows(2) {
            if let [(v0, a), (v1, b)] = *w
                && v0 == v1
            {
                union_find::join(&mut parent, a, b);
            }
        }
        let mut out = union_find::groups(&mut parent, faces.iter().copied().enumerate());
        out.sort_by_key(|p| p.first().map(|x| x.0));
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_surface::{Plane, Surface};

    use crate::*;

    /// A face of a solid, sides `[mat, void]`, whose one loop is a lone vertex at `v`.
    fn face_at(d: &mut Draft, v: VertexId, mat: ShellId, void: ShellId) -> FaceId {
        let edge = d
            .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))
            .unwrap();
        let lone = EdgeUse::new(edge, Sense::Forward, UseGeom::Point(Point2::new(0.0, 0.0)));
        d.add_face(FaceRecord::new(
            Surface::Plane(Plane::new(Frame::WORLD)),
            [mat, void],
            vec![LoopRecord::new(vec![lone])],
        ))
        .unwrap()
    }

    fn solid() -> (Draft, ShellId, ShellId) {
        let mut d = Draft::new();
        let region = d.add_region(true).unwrap();
        let mat = d.add_shell(ShellRecord::new(region)).unwrap();
        let void = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        (d, mat, void)
    }

    #[test]
    fn faces_that_share_no_vertex_become_two_lumps() {
        let (mut d, mat, void) = solid();
        let a = d
            .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
            .unwrap();
        let b = d
            .add_vertex(VertexRecord::new(Point3::new(5.0, 0.0, 0.0)))
            .unwrap();
        let fa = face_at(&mut d, a, mat, void);
        let fb = face_at(&mut d, b, mat, void);
        assert_eq!(d.split_lumps().unwrap(), 1);
        assert_eq!(d.face(fa).unwrap().record().sides, [mat, void]);
        let [m2, v2] = d.face(fb).unwrap().record().sides;
        assert!(m2 != mat && v2 != void && m2 != v2);
        let r2 = d.shell(m2).unwrap().record().region;
        assert!(d.region(r2).unwrap().is_solid());
        assert_eq!(d.shell(v2).unwrap().record().region, RegionId::OUTSIDE);
        // nothing left to split
        assert_eq!(d.split_lumps().unwrap(), 0);
    }

    /// The split is paid for before each step: what it charged is enough, one unit less is not, and a
    /// stop met on the way comes out. Four times the faces cost about four times as much.
    #[test]
    fn a_split_into_lumps_pays_for_what_it_reads() {
        let made = |n: u32| {
            let (mut d, mat, void) = solid();
            for i in 0..n {
                let p = Point3::new(f64::from(i), 0.0, 0.0);
                let v = d.add_vertex(VertexRecord::new(p)).unwrap();
                face_at(&mut d, v, mat, void);
            }
            d
        };
        let run = |n: u32, grant: u64| {
            let mut left = grant;
            let pay = |w: u64| {
                left = left.checked_sub(w).ok_or("short")?;
                Ok(())
            };
            let said = made(n).split_lumps_by(pay, |_| "full");
            (said, grant - left)
        };
        let (said, few) = run(16, u64::MAX);
        assert_eq!(said, Ok(15));
        assert_eq!(run(16, few).0, Ok(15));
        for short in [0, 15, few / 2, few - 1] {
            assert_eq!(run(16, short).0, Err("short"));
        }
        let many = run(64, u64::MAX).1;
        assert!(many > 3 * few && many < 6 * few, "{few}, {many}");
    }

    #[test]
    fn faces_joined_at_a_vertex_stay_one_lump() {
        let (mut d, mat, void) = solid();
        let a = d
            .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
            .unwrap();
        let fa = face_at(&mut d, a, mat, void);
        let fb = face_at(&mut d, a, mat, void);
        assert_eq!(d.split_lumps().unwrap(), 0);
        assert_eq!(d.face(fb).unwrap().record().sides, [mat, void]);
        assert_eq!(d.face(fa).unwrap().record().sides, [mat, void]);
    }

    #[test]
    fn a_sheet_is_left_as_it_is() {
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let a = d
            .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
            .unwrap();
        let b = d
            .add_vertex(VertexRecord::new(Point3::new(5.0, 0.0, 0.0)))
            .unwrap();
        face_at(&mut d, a, shell, shell);
        face_at(&mut d, b, shell, shell);
        assert_eq!(d.split_lumps().unwrap(), 0);
    }
}
