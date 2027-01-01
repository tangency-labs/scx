// Written for solidcorex. Apache-2.0.
//! Display isoparm lines (the pin's `iso`): on each face, lines of constant `u` and of constant
//! `v` evenly spaced inside its parameter box, drawn on the face's display triangles.
//!
//! The display mesh ([`crate::plan`]) gives each face's triangles in `(u, v)` with their
//! corners' points; a line is cut by the triangles it crosses in `(u, v)`, and each piece is
//! mapped linearly onto its triangle. So the lines lie on the shaded triangles, never behind
//! them where the surface curves away from the chords, and stop where the face's triangles do.
//! They are display points, not geometry: drawn, never measured or modelled with.
//!
//! The face's parameter box is the extent of its triangles' `uv` (scx's faces carry no box of
//! their own: a trimmed face's box is where its boundary runs).

use std::collections::{BTreeMap, HashMap, HashSet};

use scx_brep::{Brep, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::key_bits;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;

use crate::curved::Written;
use crate::error::{TessError, TessRefusal};
use crate::face::{Capture, plan_run};
use crate::ids::{face_id, face_index};
use crate::sampled::Quality;
use crate::spec::TessSpec;
use scx_num::cert::Proofs;
use scx_tess_model::{IsoLine, MAX_ISOPARMS};

/// Most copies, a period apart, of a line on a closed direction that can cross one face.
const MAX_COPIES: usize = 8;

/// The interior isoparms of every face of `body` that [`crate::plan`] meshes under `spec`: on
/// each face, `u_count` lines of constant `u` at `u0 + i (u1 - u0) / (u_count + 1)`, `i` from 1
/// to `u_count`, over its parameter box `[u0, u1] x [v0, v1]`, then `v_count` lines of constant
/// `v` likewise. Each line is cut by the face's triangles in `(u, v)` and each piece mapped
/// linearly onto its triangle, so every point lies on a triangle of the mesh and the lines
/// follow the surface as closely as the mesh does; one polyline per run of triangles it
/// crosses, joined where consecutive triangles share a side or node (a line broken by a hole
/// or a trim gives one each side), and carried along a side into a pole the line runs into (a
/// sphere's meridian reaches both poles). A face the plan leaves out gets no lines.
///
/// # Errors
///
/// [`TessRefusal::Isoparms`] for more than [`MAX_ISOPARMS`] lines a direction; those of
/// [`crate::plan`].
pub fn isoparms(
    body: &Brep,
    spec: &TessSpec,
    u_count: usize,
    v_count: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<IsoLine>, TessError> {
    if u_count > MAX_ISOPARMS || v_count > MAX_ISOPARMS {
        return Err(TessError::Refused(TessRefusal::Isoparms {
            u: u_count,
            v: v_count,
        }));
    }
    if u_count == 0 && v_count == 0 {
        return Ok(Vec::new());
    }
    let (mesh, _, captured) = plan_run(
        body,
        spec,
        &[],
        &[],
        Capture {
            written: true,
            corners: false,
        },
        Quality::Proved,
        Proofs::Prove,
        None,
        budget,
        stop,
    )?;
    let written = captured.written;
    // The triangles the faces wrote, found in the finished mesh by face and places (a later
    // writing of one face replaces an earlier).
    let bits = |p: &Point3| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()];
    let key = |w: &Written| (w.face, w.at.each_ref().map(bits));
    let by_place: HashMap<_, _> = written.iter().map(|w| (key(w), w)).collect();
    let mut faces: BTreeMap<FaceId, Vec<&Written>> = BTreeMap::new();
    for (t, f) in mesh.triangles.iter().zip(&mesh.face_of) {
        let at = t.map(|i| mesh.positions.get(i as usize).copied());
        let [Some(a), Some(b), Some(c)] = at else {
            continue;
        };
        let Some(w) = by_place.get(&(face_id(*f), [bits(&a), bits(&b), bits(&c)])) else {
            continue;
        };
        faces.entry(face_id(*f)).or_default().push(w);
    }
    let mut out = Vec::new();
    for (id, ws) in faces {
        let Some(face) = body.face(id) else {
            continue;
        };
        let nodes = Nodes::of(&ws);
        let Some(boxed) = nodes.extent() else {
            continue;
        };
        let domain = face.surface().domain();
        let axes = [(u_count, domain.u.period()), (v_count, domain.v.period())];
        for (d, ((count, period), [lo, hi])) in axes.into_iter().zip(boxed).enumerate() {
            // A node within a billionth of the extent of the line is on it (see [`Nodes::line`]).
            let near = (hi - lo) * 1e-9;
            for i in 1..=count {
                let c = lo + (i as f64 / (count + 1) as f64) * (hi - lo);
                for c in copies([lo, hi], c, period) {
                    out.extend(nodes.line(d, c, near).into_iter().map(|points| IsoLine {
                        face: face_index(id),
                        points,
                    }));
                }
            }
        }
    }
    Ok(out)
}

/// The values of the surface's parameter `d`, `c` and its copies a whole `period` along, that
/// lie within the face's extent in `d` (`c` alone on an open direction).
fn copies([lo, hi]: [f64; 2], c: f64, period: Option<f64>) -> Vec<f64> {
    let Some(per) = period.filter(|p| p.is_finite() && *p > 0.0) else {
        return vec![c];
    };
    let first = c + per * ((lo - c) / per).ceil();
    (0..MAX_COPIES)
        .map(|k| first + per * k as f64)
        .take_while(|x| *x < hi)
        .collect()
}

/// Where a line crosses a triangle's side: at one of its nodes, or inside the side between two.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Crossing {
    /// At node `i`.
    Node(u32),
    /// Inside the side between nodes `i < j`.
    Side(u32, u32),
}

impl Crossing {
    /// The nodes the crossing is on.
    fn nodes(self) -> [Option<u32>; 2] {
        match self {
            Self::Node(i) => [Some(i), None],
            Self::Side(i, j) => [Some(i), Some(j)],
        }
    }
}

/// One triangle's piece of a line: its ends' parameter along the line, where they cross the
/// triangle's sides, and their points.
struct Piece {
    x: [f64; 2],
    at: [Crossing; 2],
    points: [Point3; 2],
}

/// A face's display triangles in `(u, v)`: its nodes' parameters and points, and the triangles.
/// Triangles that share a node share its index; a seam's two uses, a period apart in `uv`, are
/// two nodes.
struct Nodes {
    uv: Vec<Point2>,
    at: Vec<Point3>,
    pole: Vec<bool>,
    /// Each triangle's three nodes.
    corners: Vec<[u32; 3]>,
}

impl Nodes {
    fn of(written: &[&Written]) -> Self {
        // By value: -0.0 and 0.0 are one parameter.
        let key = |q: &Point2| [q.x, q.y].map(key_bits);
        let mut index: HashMap<[u64; 2], u32> = HashMap::new();
        let mut out = Self {
            uv: Vec::new(),
            at: Vec::new(),
            pole: Vec::new(),
            corners: Vec::with_capacity(written.len()),
        };
        for w in written {
            let mut corner = [0u32; 3];
            for (k, slot) in corner.iter_mut().enumerate() {
                let (Some(q), Some(p), Some(pole)) = (w.uv.get(k), w.at.get(k), w.pole.get(k))
                else {
                    continue;
                };
                *slot = *index.entry(key(q)).or_insert_with(|| {
                    out.uv.push(*q);
                    out.at.push(*p);
                    out.pole.push(*pole);
                    (out.uv.len() - 1) as u32
                });
            }
            out.corners.push(corner);
        }
        out
    }

    /// The `u` and `v` extents of the nodes.
    fn extent(&self) -> Option<[[f64; 2]; 2]> {
        let mut out = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
        for q in &self.uv {
            for (d, e) in out.iter_mut().enumerate() {
                let x = comp(q, d);
                e[0] = e[0].min(x);
                e[1] = e[1].max(x);
            }
        }
        out.iter()
            .all(|e| e[0].is_finite() && e[1].is_finite() && e[0] < e[1])
            .then_some(out)
    }

    /// The line where parameter `d` is `c` on the triangles: each triangle it crosses gives the
    /// piece between the two sides it crosses, its ends the sides' points at the crossing
    /// (straight on its flat triangle). A side is crossed by the half-open rule (one end at or
    /// below `c`, the other above), so a line through a node or along a side between two
    /// triangles is taken once. Pieces join where one ends on the very side or node of the mesh
    /// the next starts on (two triangles sharing it), never by distance. A polyline that ends
    /// on a side at a node where the surface collapses along `d` (a pole the line runs into,
    /// every value of `d` the same point there) is carried along that side to the node, so a
    /// line into a pole reaches it.
    ///
    /// A node within `near` of the line in `d` is taken as on it. A row of nodes a rounding off
    /// the line (a sphere cap's middle row, its box symmetric about it) would else be crossed
    /// by every side of each node's fan a rounding from the node, pieces of no length between
    /// sides that are not shared, and the line would break into one run per node (PF4652).
    fn line(&self, d: usize, c: f64, near: f64) -> Vec<Vec<Point3>> {
        let o = 1 - d;
        let corner = |i: u32| Some((*self.uv.get(i as usize)?, *self.at.get(i as usize)?));
        let mut pieces: Vec<Piece> = Vec::new();
        for &[i0, i1, i2] in &self.corners {
            let (Some(a), Some(b), Some(e)) = (corner(i0), corner(i1), corner(i2)) else {
                continue;
            };
            let mut hits: Vec<(f64, Crossing, Point3)> = Vec::with_capacity(2);
            for ((ip, p), (iq, q)) in [((i0, a), (i1, b)), ((i1, b), (i2, e)), ((i2, e), (i0, a))] {
                let on = |x: f64| if (x - c).abs() <= near { c } else { x };
                let (pd, qd) = (on(comp(&p.0, d)), on(comp(&q.0, d)));
                if (pd <= c) != (qd <= c) {
                    let s = (c - pd) / (qd - pd);
                    // Exactly at a node (s is exactly 0 or 1 there): that node, its own point.
                    let (at, x, point) = if s == 0.0 {
                        (Crossing::Node(ip), comp(&p.0, o), p.1)
                    } else if s == 1.0 {
                        (Crossing::Node(iq), comp(&q.0, o), q.1)
                    } else {
                        (
                            Crossing::Side(ip.min(iq), ip.max(iq)),
                            comp(&p.0, o) + s * (comp(&q.0, o) - comp(&p.0, o)),
                            p.1 + (q.1 - p.1) * s,
                        )
                    };
                    hits.push((x, at, point));
                }
            }
            if let [(x0, a0, p0), (x1, a1, p1)] = hits.as_slice() {
                if x0 < x1 {
                    pieces.push(Piece {
                        x: [*x0, *x1],
                        at: [*a0, *a1],
                        points: [*p0, *p1],
                    });
                } else if x1 < x0 {
                    pieces.push(Piece {
                        x: [*x1, *x0],
                        at: [*a1, *a0],
                        points: [*p1, *p0],
                    });
                }
            }
        }
        pieces.sort_by(|a, b| a.x[0].total_cmp(&b.x[0]));
        // Each piece by where it starts; a piece no other ends where it starts heads a polyline.
        let mut starting: HashMap<Crossing, Vec<usize>> = HashMap::new();
        for (k, piece) in pieces.iter().enumerate() {
            starting.entry(piece.at[0]).or_default().push(k);
        }
        let ends: HashSet<Crossing> = pieces.iter().map(|p| p.at[1]).collect();
        let mut used = vec![false; pieces.len()];
        let mut lines = Vec::new();
        for head in 0..pieces.len() {
            let Some(first) = pieces.get(head) else {
                continue;
            };
            if used.get(head).copied().unwrap_or(true) || ends.contains(&first.at[0]) {
                continue;
            }
            let mut line = Vec::new();
            if let Some(p) = self.to_pole(first.at[0], first.x[0], o, false) {
                line.push(p);
            }
            line.push(first.points[0]);
            let mut k = head;
            while let Some(piece) = pieces.get(k) {
                if let Some(u) = used.get_mut(k) {
                    *u = true;
                }
                line.push(piece.points[1]);
                let next = starting
                    .get(&piece.at[1])
                    .and_then(|ks| ks.iter().find(|&&j| !used.get(j).copied().unwrap_or(true)));
                if let Some(&j) = next {
                    k = j;
                } else {
                    if let Some(p) = self.to_pole(piece.at[1], piece.x[1], o, true) {
                        line.push(p);
                    }
                    break;
                }
            }
            line.dedup();
            if line.len() >= 2 {
                lines.push(line);
            }
        }
        lines
    }

    /// The point of a node of `at` that is a pole and lies on along the line from `x` (beyond
    /// it at the line's `end`, before it at its start), if there is one: the pole the line runs
    /// into along that side. A line that ends exactly on a node (a column of nodes at the
    /// line's parameter, as an odd count puts on a sphere's middle meridian) is carried, the
    /// same way, along a side from that node to a pole of one of its triangles: the half-open
    /// rule crosses no side of a fan triangle whose other corners lie on one side of the line,
    /// and every one of the pole's places is the one point.
    fn to_pole(&self, at: Crossing, x: f64, o: usize, end: bool) -> Option<Point3> {
        let pole = |i: u32| {
            let q = self.uv.get(i as usize)?;
            let ahead = if end {
                comp(q, o) >= x
            } else {
                comp(q, o) <= x
            };
            if ahead && self.pole.get(i as usize).copied().unwrap_or(false) {
                self.at.get(i as usize).copied()
            } else {
                None
            }
        };
        if let Some(p) = at.nodes().into_iter().flatten().find_map(pole) {
            return Some(p);
        }
        let Crossing::Node(n) = at else {
            return None;
        };
        self.corners
            .iter()
            .filter(|c| c.contains(&n))
            .find_map(|c| c.iter().copied().find_map(pole))
    }
}

/// Coordinate `d` of a parameter pair.
fn comp(q: &Point2, d: usize) -> f64 {
    if d == 0 { q.x } else { q.y }
}
