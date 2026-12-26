// Written for solidcorex. Apache-2.0.
//! A built lump thinner than the resolution is removed (PF3270, Brett 12-12: "if the
//! geometry being generated is less than the document resolution, it should not exist").
//!
//! The guard ([`crate::guard`]) and the stages before it remove the sub-resolution pieces
//! they read at their contacts (a lost solid, a film, a lens, a dip). A lump the build keeps
//! as faces of its own can still be one: a pin's cap leaning `2e-4` under a block's bottom
//! face, its rim's highest point `6e-6` into the block, intersected, was built as a lump of
//! two faces `6e-6` thick at most. Once the selection is built, every solid region bounded by
//! faces with void on their other side alone is read here: where every face of it lies within
//! a slab over the plane of one of its planar faces, the slab proved thinner than the
//! resolution ([`proved_thickness`]), the lump is removed whole, its faces named
//! ([`Removal::Opened`]: a solid between voids) and the result records it. A lump not proved
//! under the resolution (one of whose faces is not a plane, a cylinder's or a cone's piece
//! bounded by lines and conic arcs, or one at the resolution or past it) is kept, as before
//! (the ruling's (e): nothing at or above the resolution is removed).
//!
//! The proof is exact: a height over a plane is affine on a plane and along each ruling of a
//! cylinder or a cone, so a piece's heights are bounded by its boundary's
//! ([`crate::guard::piece_heights_over`]); no point is sampled and no tolerance raised.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Removal, Removed, Warning, WarningKind};
use scx_brep::{Draft, EdgeId, Entity, FaceId, RegionId, ShellId, VertexId};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

/// Removes from `draft` every solid lump proved thinner than `zone` (the resolution), naming
/// its faces in `warnings` and recording it on the draft: the lump lies in a slab of
/// thickness under `zone` over one of its planes, so its volume is at most its projection's
/// area (at most half the sum of its faces' area bounds, as every line across the slab
/// crosses its boundary twice) times the zone.
///
/// A lump is a solid region whose every bounding face has a void region on its other side,
/// whose shells hold no wire or lone vertex, and whose faces make up the whole of each void
/// shell beside it (it touches no other face): removing it leaves the rest of the draft as it
/// was. Any other region is not read.
///
/// Its work: one pass over the draft's shells and faces; per lump, the vertex points of the
/// first faces or so (a dot product each) per distinct planar normal tried as the slab's
/// plane, each try ending once the points span the zone (a block's side faces end it at
/// once); only a lump the points do not reject reads its faces' boundaries
/// ([`proved_thickness`], PF3835).
pub(crate) fn remove_thin(draft: &mut Draft, zone: f64, warnings: &mut Vec<Warning>) {
    // perf: one pass over shells and faces on every non-cellular build (PF3270); the heights
    // only for a region every face of which has void beside it.
    let solid: BTreeSet<RegionId> = draft
        .regions()
        .filter(|r| r.is_solid() && !r.is_outside())
        .map(scx_brep::Region::id)
        .collect();
    if solid.is_empty() {
        return;
    }
    let mut region_of: BTreeMap<ShellId, RegionId> = BTreeMap::new();
    let mut wired: BTreeSet<RegionId> = BTreeSet::new();
    for s in draft.shells() {
        let r = s.record().region;
        region_of.insert(s.id(), r);
        if !s.record().wires.is_empty() || !s.record().lone_vertices.is_empty() {
            wired.insert(r);
        }
    }
    let mut faces_of: BTreeMap<RegionId, Vec<FaceId>> = BTreeMap::new();
    let mut beside: BTreeMap<RegionId, BTreeSet<ShellId>> = BTreeMap::new();
    let mut shell_faces: BTreeMap<ShellId, Vec<FaceId>> = BTreeMap::new();
    let mut not_lump: BTreeSet<RegionId> = wired;
    for f in draft.faces() {
        let sides = f.record().sides;
        for s in sides {
            shell_faces.entry(s).or_default().push(f.id());
        }
        let [r0, r1] = sides.map(|s| region_of.get(&s).copied());
        let [s0, s1] = [r0, r1].map(|r| r.is_some_and(|r| solid.contains(&r)));
        match (r0, r1, s0, s1) {
            (Some(r), _, true, false) => {
                faces_of.entry(r).or_default().push(f.id());
                beside.entry(r).or_default().insert(sides[1]);
            }
            (_, Some(r), false, true) => {
                faces_of.entry(r).or_default().push(f.id());
                beside.entry(r).or_default().insert(sides[0]);
            }
            (Some(a), Some(b), true, true) => {
                not_lump.insert(a);
                not_lump.insert(b);
            }
            _ => {}
        }
    }
    for (r, faces) in faces_of {
        if not_lump.contains(&r) {
            continue;
        }
        let own: BTreeSet<FaceId> = faces.iter().copied().collect();
        let far = beside.get(&r).cloned().unwrap_or_default();
        let alone = far.iter().all(|s| {
            shell_faces
                .get(s)
                .is_none_or(|fs| fs.iter().all(|f| own.contains(f)))
        });
        if !alone || proved_thickness(draft, &faces, zone).is_none() {
            continue;
        }
        let area = 0.5
            * faces
                .iter()
                .filter_map(|&f| draft.face(f))
                .map(|f| {
                    f.uv_box()
                        .map_or(f64::INFINITY, |b| crate::removed::area_over(f.surface(), b))
                })
                .sum::<f64>();
        let shells: Vec<ShellId> = region_of
            .iter()
            .filter(|&(_, &of)| of == r)
            .map(|(&s, _)| s)
            .chain(far)
            .collect();
        remove(draft, &own, &shells, r);
        warnings.extend(faces.iter().map(|&f| Warning {
            entity: Entity::Face(f),
            kind: WarningKind::FeatureRemoved {
                how: Removal::Opened,
            },
        }));
        draft.note_removed(Removed {
            how: Removal::Opened,
            area,
            bound: area * zone,
            owed: None,
        });
    }
}

/// The thickness of the slab over the plane of one of the planar `faces` that holds them all,
/// with rounding, where it is under `zone`: each face's heights over that plane read on its
/// boundary ([`crate::guard::piece_heights_over`]). `None` where no planar face's slab is
/// proved under it.
///
/// Two exact shortcuts keep the many candidates cheap (PF3835). The lump's vertex points are
/// read face by face, as far as a candidate needs, and kept; a candidate normal over which
/// they span `zone` or more, past their rounding, cannot hold the lump (the full reading
/// includes those points), so it is rejected without reading any face's boundary. Rounding
/// only ever keeps a candidate for the full reading. A candidate normal equal or opposite to
/// one already tried reads the same span (a plane's offset moves every height alike), so it is
/// skipped: a plate of many coplanar faces tries one normal, not one per face. A lump with no
/// vertex (faces of whole circles) goes straight to the full reading.
fn proved_thickness(draft: &Draft, faces: &[FaceId], zone: f64) -> Option<f64> {
    let mut vertices = Vertices::new(draft, faces);
    let mut tried: Vec<Vec3> = Vec::new();
    faces.iter().find_map(|&f| {
        let Surface::Plane(p) = draft.face(f)?.surface() else {
            return None;
        };
        let (o, n) = (p.frame().origin(), p.frame().z().as_vec());
        if tried.iter().any(|&t| same_line(t, n)) {
            return None;
        }
        tried.push(n);
        if vertices.span_reaches(o, n, zone) {
            return None;
        }
        let (mut lo, mut hi, mut rounding) = (f64::INFINITY, f64::NEG_INFINITY, 0.0_f64);
        for &g in faces {
            let h = crate::guard::piece_heights_over(o, n, draft.face(g)?)?;
            lo = lo.min(h.lo);
            hi = hi.max(h.hi);
            rounding = rounding.max(h.rounding());
            if hi - lo + rounding >= zone {
                return None;
            }
        }
        Some(hi - lo + rounding)
    })
}

/// The points of a lump's vertices, read from its faces' loops one face at a time as they
/// are asked for, and kept.
struct Vertices<'d, 'f> {
    draft: &'d Draft,
    faces: &'f [FaceId],
    /// How many of `faces` are read.
    read: usize,
    points: Vec<Point3>,
    /// The largest coordinate magnitude among `points`.
    reach: f64,
}

impl<'d, 'f> Vertices<'d, 'f> {
    const fn new(draft: &'d Draft, faces: &'f [FaceId]) -> Self {
        Self {
            draft,
            faces,
            read: 0,
            points: Vec::new(),
            reach: 0.0,
        }
    }

    /// Reads the next face's vertices; `false` where every face is read.
    fn more(&mut self) -> bool {
        let Some(&f) = self.faces.get(self.read) else {
            return false;
        };
        self.read += 1;
        if let Some(face) = self.draft.face(f) {
            // Each use's start: every vertex of a loop once.
            for v in face
                .loops()
                .flat_map(scx_brep::Loop::uses)
                .filter_map(scx_brep::Use::start)
            {
                let p = v.point();
                self.reach = self.reach.max(p.x.abs().max(p.y.abs()).max(p.z.abs()));
                self.points.push(p);
            }
        }
        true
    }

    /// Whether the points read so far stand `zone` or more apart over the plane through `o`
    /// square to the unit `n`, past rounding: the lump is then not within a `zone` slab of
    /// it. Reads further faces' points only while the span is short.
    fn span_reaches(&mut self, o: Point3, n: Vec3, zone: f64) -> bool {
        let reach = self.reach.max(o.x.abs().max(o.y.abs()).max(o.z.abs()));
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        let mut seen = 0;
        loop {
            for &p in self.points.iter().skip(seen) {
                let h = (p - o).dot(n);
                lo = lo.min(h);
                hi = hi.max(h);
            }
            seen = self.points.len();
            let rounding = crate::guard::coordinate_rounding(self.reach.max(reach));
            if hi - lo - rounding >= zone {
                return true;
            }
            if !self.more() {
                return false;
            }
        }
    }
}

/// Whether the unit normals `a` and `b` are equal or opposite, bit for bit.
fn same_line(a: Vec3, b: Vec3) -> bool {
    (a.x == b.x && a.y == b.y && a.z == b.z) || (a.x == -b.x && a.y == -b.y && a.z == -b.z)
}

/// Removes the lump's faces `own`, the edges only they use, the vertices only those edges
/// end at, its `shells` and its region `r`.
fn remove(draft: &mut Draft, own: &BTreeSet<FaceId>, shells: &[ShellId], r: RegionId) {
    let mut edges: BTreeSet<EdgeId> = BTreeSet::new();
    for &f in own {
        if let Some(face) = draft.face(f) {
            edges.extend(
                face.record()
                    .loops
                    .iter()
                    .flat_map(|l| &l.uses)
                    .map(|u| u.edge),
            );
        }
    }
    let gone: BTreeSet<EdgeId> = edges
        .into_iter()
        .filter(|&e| {
            draft
                .edge(e)
                .is_some_and(|ed| ed.fins().all(|fin| own.contains(&fin.face)))
        })
        .collect();
    let mut lone: BTreeSet<VertexId> = BTreeSet::new();
    for &e in &gone {
        let Some(ed) = draft.edge(e) else { continue };
        for v in [ed.start(), ed.end()]
            .into_iter()
            .flatten()
            .map(scx_brep::Vertex::id)
        {
            if draft
                .vertex(v)
                .is_some_and(|x| x.edges().all(|o| gone.contains(&o.id())))
            {
                lone.insert(v);
            }
        }
    }
    for &f in own {
        draft.remove_face(f);
    }
    for e in gone {
        draft.remove_edge(e);
    }
    for v in lone {
        draft.remove_vertex(v);
    }
    for &s in shells {
        draft.remove_shell(s);
    }
    draft.remove_region(r);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_normal_is_the_same_line_as_itself_and_its_opposite_only() {
        let n = Vec3::new(0.0, 0.6, 0.8);
        assert!(same_line(n, n));
        assert!(same_line(n, Vec3::new(-0.0, -0.6, -0.8)));
        assert!(!same_line(n, Vec3::new(0.0, 0.6, 0.8 + f64::EPSILON)));
        assert!(!same_line(n, Vec3::new(0.0, 0.8, 0.6)));
    }
}
