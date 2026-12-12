// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel-adapter boolean tests (`crates/kernel-solidcore/src/*`, PF3018 batch
//! B8), restated as scx booleans, each judged against a closed form, exact counts, the
//! operands' own geometry or a Full check: the shared helpers here, the tests in the files
//! below.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::map_unwrap_or,
    clippy::type_complexity
)]

pub mod cases;
pub mod history;

use std::collections::BTreeSet;

use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::{Done, PlainCx, Scratch};
use scx_brep::{Brep, Changes, Document, Entity, FaceId, Operand, Origin};
use scx_check::{Class, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

pub fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The frame at `o` along `z`, its x axis `x`.
pub fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(Point3::from(o), Vec3::from(z), Vec3::from(x)).unwrap()
}

/// SolidCraft's `box_solid(lo, hi)`.
pub fn boxed(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let f = frame(lo, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let size = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    made::block(&f, size, &Document::default()).unwrap().body
}

/// SolidCraft's `cylinder(base, axis, radius, height)`: the axis's x direction is any
/// direction square to it.
pub fn cylinder(base: [f64; 3], axis: [f64; 3], r: f64, h: f64) -> Brep {
    let x = if axis[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let f = frame(base, axis, x);
    made::cylinder(&f, mm(r), mm(h), &Document::default())
        .unwrap()
        .body
}

/// SolidCraft's `sphere(centre, radius)`.
pub fn sphere(c: [f64; 3], r: f64) -> Brep {
    let f = frame(c, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    made::sphere(&f, mm(r), &Document::default()).unwrap().body
}

pub fn try_run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Done<NoItems>, String> {
    boolean(a, b, op, &mut PlainCx::new().cx(&Document::default())).map_err(|e| format!("{e:?}"))
}

pub fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Done<NoItems> {
    try_run(a, b, op).unwrap_or_else(|e| panic!("{op:?}: {e}"))
}

pub fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The shells of `b`'s solid regions: SolidCraft's `shell_count` (a cavity is a second shell
/// of its solid).
pub fn solid_shells(b: &Brep) -> usize {
    b.regions()
        .filter(|g| g.is_solid())
        .map(|g| g.shells().count())
        .sum()
}

/// The solid regions of `b`: SolidCraft's lumps.
pub fn solids(b: &Brep) -> usize {
    b.regions().filter(|g| g.is_solid()).count()
}

/// `b` checks (Full) as a solid with nothing found.
pub fn clean_solid(b: &Brep, what: &str) {
    let doc = Document::default();
    let r = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(r.class, Class::Solid, "{what}: {r:?}");
    assert!(r.list.is_empty() && r.undecided.is_empty(), "{what}: {r:?}");
}

const fn op(k: u32) -> Operand {
    Operand::from_raw(k)
}

/// What became of a result face, SolidCraft's `Change`: read from the Boolean's own changes
/// for operand 0's faces (kept with its id, touched, or cut), from its origins for the rest.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Fate {
    /// An operand's face, untouched.
    Kept,
    /// An operand's face, its boundary or record changed.
    Modified,
    /// One of two or more pieces of an operand's face.
    Split,
    /// Two or more operand faces made one.
    Merged,
    /// From no operand face.
    Generated,
}

/// A Boolean or merge's result with its history traced to the operands.
pub struct Traced {
    pub done: Done<NoItems>,
    /// The history joined from leaves named operands `0..` ([`Changes::join_all`]).
    pub joined: Changes,
}

impl Traced {
    pub fn body(&self) -> &Brep {
        &self.done.body
    }

    /// The operand faces result face `f` came from, as (operand, face), sorted.
    pub fn origins(&self, f: FaceId) -> Vec<(u32, FaceId)> {
        let mut out: Vec<(u32, FaceId)> = self
            .joined
            .faces
            .origins(f)
            .map(|o| {
                o.iter()
                    .filter_map(|o| match *o {
                        Origin::Operand(k, Entity::Face(g)) => Some((k.raw(), g)),
                        _ => None,
                    })
                    .collect()
            })
            .unwrap_or_default();
        out.sort();
        out.dedup();
        out
    }

    /// Every result face's fate and origins, by face id.
    pub fn faces(&self, operands: &[&Brep]) -> Vec<(FaceId, Fate, Vec<(u32, FaceId)>)> {
        let c = &self.done.changes.faces;
        self.body()
            .faces()
            .map(|f| {
                let id = f.id();
                let from = self.origins(id);
                let fate = match from.as_slice() {
                    [] => Fate::Generated,
                    [_, _, ..] => Fate::Merged,
                    &[(0, g)] => {
                        let pieces = self
                            .body()
                            .faces()
                            .filter(|h| self.origins(h.id()) == [(0, g)])
                            .count();
                        if pieces > 1 || c.split_of(g).is_some() {
                            Fate::Split
                        } else if g == id && c.touch(id).is_none() && c.origins(id).is_none() {
                            Fate::Kept
                        } else {
                            Fate::Modified
                        }
                    }
                    &[(k, g)] => {
                        let pieces = self
                            .body()
                            .faces()
                            .filter(|h| self.origins(h.id()) == [(k, g)])
                            .count();
                        if pieces > 1 {
                            Fate::Split
                        } else if same_boundary(self.body(), id, operands[k as usize], g) {
                            Fate::Kept
                        } else {
                            Fate::Modified
                        }
                    }
                };
                (id, fate, from)
            })
            .collect()
    }

    /// The result faces by fate: `[kept, modified, split, merged, generated]`, SolidCraft's
    /// `changes`.
    pub fn counts(&self, operands: &[&Brep]) -> [usize; 5] {
        let mut n = [0; 5];
        for (_, fate, _) in self.faces(operands) {
            n[fate as usize] += 1;
        }
        n
    }

    /// The result faces from operand face `(k, g)`.
    pub fn from(&self, k: u32, g: FaceId) -> Vec<FaceId> {
        self.body()
            .faces()
            .map(scx_brep::Face::id)
            .filter(|&f| self.origins(f).contains(&(k, g)))
            .collect()
    }

    /// The edges born where two operands meet, as the (operand, face) each lies on:
    /// SolidCraft's `meets`.
    pub fn meets(&self) -> BTreeSet<Vec<(u32, FaceId)>> {
        self.body()
            .edges()
            .filter_map(|e| {
                let o = self.joined.edges.origins(e.id())?;
                if o.iter()
                    .any(|o| matches!(o, Origin::Operand(_, Entity::Edge(_))))
                {
                    return None;
                }
                let mut faces: Vec<(u32, FaceId)> = o
                    .iter()
                    .filter_map(|o| match *o {
                        Origin::Operand(k, Entity::Face(g)) => Some((k.raw(), g)),
                        _ => None,
                    })
                    .collect();
                faces.sort();
                faces.dedup();
                (!faces.is_empty()).then_some(faces)
            })
            .collect()
    }

    /// The operand edges `(k, e)` the result's edges carry, each once.
    pub fn carried_edges(&self, k: u32) -> BTreeSet<scx_brep::EdgeId> {
        self.body()
            .edges()
            .filter_map(|e| self.joined.edges.origins(e.id()))
            .flat_map(|o| o.iter().copied().collect::<Vec<_>>())
            .filter_map(|o| match o {
                Origin::Operand(j, Entity::Edge(g)) if j.raw() == k => Some(g),
                _ => None,
            })
            .collect()
    }

    /// SolidCraft's `verified`: every result face has an origin, and lies on the surface of
    /// each operand face it names (the Boolean keeps a face's surface as it was).
    pub fn verified(&self, operands: &[&Brep]) {
        for f in self.body().faces() {
            let from = self.origins(f.id());
            assert!(!from.is_empty(), "face {:?} has no origin", f.id());
            for (k, g) in from {
                let og = operands[k as usize].face(g).unwrap();
                assert_eq!(
                    f.surface(),
                    og.surface(),
                    "face {:?} lies on operand {k}'s face {g:?}",
                    f.id()
                );
            }
        }
    }
}

/// Whether result face `f` of `r` has the same boundary as face `g` of `o`: as many loops,
/// and the same corner points.
fn same_boundary(r: &Brep, f: FaceId, o: &Brep, g: FaceId) -> bool {
    let corners = |b: &Brep, f: FaceId| -> (usize, Vec<[i64; 3]>) {
        let face = b.face(f).unwrap();
        #[allow(clippy::cast_possible_truncation)]
        let mut pts: Vec<[i64; 3]> = face
            .loops()
            .flat_map(|l| l.uses().map(|u| u.start().point()).collect::<Vec<_>>())
            .map(|p| [p.x, p.y, p.z].map(|c| (c * 1e6).round() as i64))
            .collect();
        pts.sort_unstable();
        (face.loops().count(), pts)
    };
    corners(r, f) == corners(o, g)
}

/// `a op b`, traced: operands 0 and 1.
pub fn traced(a: &Brep, b: &Brep, which: BooleanOp) -> Traced {
    let done = run(a, b, which);
    let joined = Changes::of_operand(a, op(0)).join(
        &Changes::of_operand(b, op(1)),
        done.changes.clone(),
        &done.body,
        op(1),
    );
    Traced { done, joined }
}

/// The union of `operands` as a merge selects it, traced: operand `k` is `operands[k]`.
pub fn united(operands: &[&Brep]) -> Traced {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let mut cx = pc.cx(&doc);
    let rule = scx_boolean::Rule {
        solid: &|m: scx_boolean::Membership| m != scx_boolean::Membership::NONE,
        faces: scx_boolean::Faces::Boundary,
    };
    let done = scx_boolean::merge(operands, &mut cx)
        .unwrap()
        .select(&rule, &mut cx)
        .unwrap();
    let leaves: Vec<Changes> = operands
        .iter()
        .zip(0u32..)
        .skip(1)
        .map(|(b, k)| Changes::of_operand(b, op(k)))
        .collect();
    let tools: Vec<(&Changes, Operand)> =
        leaves.iter().zip(1u32..).map(|(c, k)| (c, op(k))).collect();
    let joined =
        Changes::of_operand(operands[0], op(0)).join_all(&tools, done.changes.clone(), &done.body);
    Traced { done, joined }
}

/// The face of `b` on the plane through `p` square to `n` (either way).
pub fn plane_face(b: &Brep, n: [f64; 3], p: [f64; 3]) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            scx_surface::Surface::Plane(pl) => {
                let fr = pl.frame();
                let (z, o) = (*fr.z(), fr.origin());
                let d = (p[0] - o.x) * z.x + (p[1] - o.y) * z.y + (p[2] - o.z) * z.z;
                (z.x * n[0] + z.y * n[1] + z.z * n[2]).abs() > 0.99 && d.abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .unwrap_or_else(|| panic!("no face along {n:?} through {p:?}"))
}
