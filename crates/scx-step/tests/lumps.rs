// Written for solidcorex. Apache-2.0.
//! A solid of several outer shells driven through the shared finishing step (PF1778, the pin's
//! `disconnected_closed_faces_keep_every_material_component`): each outer shell is a lump of
//! its own, with a solid region of its own and a shell of its own in the outside, and a void
//! lines the lump of the outer shell before it. Truths are closed forms: boxes of `2 x 3 x 4`
//! (24 each) apart along x, and a `1 x 1 x 1` cavity (1).

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::collections::BTreeMap;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::Scope;
use scx_curve::{Curve, Line};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::Stop;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};
use scx_step::assemble::{Assembler, BoundSpec, EdgeSpec, FaceSpec, ShellSpec};
use scx_step::{ShellRole, SolidOrSheet, Uncertainty};
use scx_surface::{Plane, Surface};

/// Each face's corners, counter-clockwise about its outward normal.
const FACES: [[usize; 4]; 6] = [
    [0, 2, 3, 1],
    [4, 5, 7, 6],
    [0, 1, 5, 4],
    [2, 6, 7, 3],
    [0, 4, 6, 2],
    [1, 3, 7, 5],
];

/// An axis-aligned box from `min` of `size`, in plan shell `shell`; a void's faces point
/// into it (out of the solid around it).
struct Block {
    min: [f64; 3],
    size: [f64; 3],
    shell: usize,
    void: bool,
}

impl Block {
    fn corner(&self, i: usize) -> Point3 {
        let at = |k: usize, bit: usize| self.min[k] + if i & bit == 0 { 0.0 } else { self.size[k] };
        Point3::new(at(0, 1), at(1, 2), at(2, 4))
    }
}

/// The blocks fed to the assembler with shells of `roles`: the body, its material region count,
/// whether the import check is clean, and its volume.
fn assemble(roles: &[ShellRole], blocks: &[Block]) -> (Brep, usize, bool, f64) {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let shells = roles
        .iter()
        .enumerate()
        .map(|(i, &role)| ShellSpec {
            entity: 100 + i as u64,
            role,
            reversed: false,
        })
        .collect();
    let mut asm = Assembler::new(
        &doc,
        SolidOrSheet::Solid,
        Uncertainty::Absent,
        scx_step::ProvedTo::Document,
        shells,
        None,
    );
    let mut budget = cx.budget();
    for (b, block) in blocks.iter().enumerate() {
        let base = 1000 * b as u64;
        let mut edges: BTreeMap<(usize, usize), (EdgeId, Sense)> = BTreeMap::new();
        for (f, quad) in FACES.iter().enumerate() {
            let mut uses = Vec::new();
            for k in 0..4 {
                let (p, q) = (quad[k], quad[(k + 1) % 4]);
                let (lo, hi) = (p.min(q), p.max(q));
                let edge = match edges.get(&(lo, hi)) {
                    Some(&e) => e,
                    None => {
                        let start = asm.add_vertex(base + lo as u64, block.corner(lo)).unwrap();
                        let end = asm.add_vertex(base + hi as u64, block.corner(hi)).unwrap();
                        let line = Line::new(block.corner(lo), block.corner(hi) - block.corner(lo))
                            .unwrap();
                        let key = base + 10 + 10 * lo as u64 + hi as u64;
                        let spec = EdgeSpec {
                            entity: key,
                            curve_entity: 500 + key,
                            curve: Curve::Line(line),
                            start,
                            end,
                            same_sense: true,
                        };
                        let e = asm.add_edge(spec, &mut budget, cx.stop).unwrap();
                        edges.insert((lo, hi), e);
                        e
                    }
                };
                uses.push((edge.0, if p == lo { edge.1 } else { edge.1.reversed() }));
            }
            let [a, b2, c, _] = quad.map(|i| block.corner(i));
            let mut out: Vec3 = (b2 - a).cross(c - b2);
            if block.void {
                uses = uses.iter().rev().map(|&(e, s)| (e, s.reversed())).collect();
                out = -out;
            }
            asm.add_face(FaceSpec {
                entity: base + 200 + f as u64,
                shell: block.shell,
                surface: Surface::Plane(Plane::new(Frame::new(a, out, b2 - a).unwrap())),
                natural: true,
                bounds: vec![BoundSpec {
                    uses,
                    outer: true,
                    pcurves: Vec::new(),
                }],
                points: Vec::new(),
            });
        }
    }
    let (body, _) = asm.finish(&mut cx).unwrap();
    let clean = scx_check::check(&body, &mut cx, Scope::Import)
        .unwrap()
        .is_clean();
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    let v = mass(&body, &spec, cx.scratch, &mut cx.budget(), cx.stop)
        .unwrap()
        .volume;
    let solids = body.regions().filter(|r| r.is_solid()).count();
    (body, solids, clean, v)
}

fn block(x: f64, shell: usize) -> Block {
    Block {
        min: [x, 0.0, 0.0],
        size: [2.0, 3.0, 4.0],
        shell,
        void: false,
    }
}

fn cavity(x: f64, shell: usize) -> Block {
    Block {
        min: [x + 0.5, 1.0, 1.0],
        size: [1.0, 1.0, 1.0],
        shell,
        void: true,
    }
}

/// SolidCraft's two boxes apart, each its own outer shell: two lumps, volume 48 (on main
/// before PF1778, "shell s0 is in pieces": both lumps had the one outside shell).
#[test]
fn two_outer_shells_are_two_lumps() {
    use ShellRole::Outer;
    let (body, solids, clean, v) = assemble(&[Outer, Outer], &[block(0.0, 0), block(10.0, 1)]);
    assert!(clean);
    assert_eq!(
        (solids, body.shells().count(), body.faces().count()),
        (2, 4, 12)
    );
    assert!((v - 48.0).abs() < 1e-9, "{v}");
}

/// A void after the second outer shell lines the second lump: 24 + 24 - 1.
#[test]
fn a_void_lines_the_lump_before_it() {
    use ShellRole::{Outer, Void};
    let (body, solids, clean, v) = assemble(
        &[Outer, Outer, Void],
        &[block(0.0, 0), block(10.0, 1), cavity(10.0, 2)],
    );
    assert!(clean);
    assert_eq!((solids, body.shells().count()), (2, 6));
    assert!((v - 47.0).abs() < 1e-9, "{v}");
    let lining = body
        .regions()
        .filter(|r| r.is_solid())
        .map(|r| r.shells().count())
        .collect::<Vec<_>>();
    assert_eq!(lining, vec![1, 2]);
}

/// One outer shell and its void, as a STEP `BREP_WITH_VOIDS` gives them: one lump, 24 - 1.
#[test]
fn one_outer_shell_and_a_void_is_one_lump() {
    use ShellRole::{Outer, Void};
    let (_, solids, clean, v) = assemble(&[Outer, Void], &[block(0.0, 0), cavity(0.0, 1)]);
    assert!(clean);
    assert_eq!(solids, 1);
    assert!((v - 23.0).abs() < 1e-9, "{v}");
}
