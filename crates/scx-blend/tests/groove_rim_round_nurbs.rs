// Written for solidcorex. Apache-2.0.
//! Row PF6348 (the case lab's `torus_groove_rim`, report a1c50011): a 20 mm cube cut to a
//! cylinder of radius 11 about z, less a torus (major 12, minor 5) about z, its NURBS twin
//! (every face its exact NURBS image, geometry promotion disabled), and the rim arcs on the
//! cube's faces rounded 1. Each arc's round ends at a corner where the plane, the cylinder
//! and the torus meet: its torus rail runs out across the cylinder's rim circle, and the
//! cylinder cuts the round there. The round is tangent to the torus along that rail, so its
//! cut by the cylinder is tangent to the rim circle (the torus's cut by the same cylinder)
//! at the rail's end, which stands 3.2e-10 past the rim. The cylinder's net ends at the rim,
//! so a cut traced over the net's own domain leaves it 2.0e-5 before the rail's end: past the
//! two zones the finish allows an unrecorded vertex (a Defect, `blend_finish`), and enough for
//! the Full check to leave the torus and the round undecided along the rail there. The cut is
//! traced over the net continued past the rim, as an analytic cylinder's is.
//!
//! **The volume**, derived without either kernel: 5619.93488047. The groove is
//! `2 int_0^10 A(z) dz`, `A` the area of the 20 mm square in the disc of radius 11, or of
//! `12 - sqrt(25 - z^2)` below `z = sqrt 24`: 5626.28325289. Each round takes off the
//! material above the balls: their centres are 1 under the flat and 6 from the torus's centre
//! circle, a plane curve `z_c(x)^2 = 36 - (12 - sqrt(x^2 + 81))^2`, and over a point `w` from
//! that curve the balls reach `9 + sqrt(1 - w^2)`, under the least of the flat, the torus and
//! the cylinder. Integrated from the curve to the contact, over the eight arcs: 6.34837242
//! (Gauss, three grids 1e-7 apart at most). The pin gives 5619.934880472664 with nurbs on,
//! 5619.934880472669 off (scx-lab-pin, pin 784a872481).
//!
//! **The volume allowance** guards against a regression; it proves nothing of where a cut
//! ends, which a volume hardly shows (2.0e-5 along a cut that leaves the rim tangentially).
//! Each round's surface, and each edge fitted on it, is within the
//! approximation tolerance (half the resolution, 5e-6 mm) of the true one, so the volume is
//! within that times the rounds' area. A round's area is at most the integral of its section's
//! arc (radius 1) over the longest of its two rails and centre curve, 14.54 mm2 an arc by the
//! same quadrature: 5e-6 x 8 x 14.54 = 5.8e-4 mm3.
//!
//! **Where the torus rails run out** is checked by itself ([`run_outs`]). The ball touches the
//! torus on the line from the torus's centre circle through the ball's centre, at 5/6 of the
//! way, so at radius 11 its centre is at radius `12 - (12 - 11) 6/5 = 10.8`, and the contact is
//! 9 x 11/10.8 from the flat's middle plane, `sqrt 24` from the torus's plane.
//!
//! **Two growths of one face.** The same cube 40 long with a groove at z = 8 and one at -8,
//! the arcs beside the land between them rounded: each cylinder face of the land is cut past
//! its upper and its lower rim, so it takes on its surface continued past both.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::collections::BTreeSet;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::record::{EdgeShape, UseGeom};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::domain::ParamDomain;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

/// The volume, derived (module docs).
const TRUTH: f64 = 5_619.934_880_47;
/// The volume of the body 40 long with two grooves, its land's arcs rounded: two of the
/// 20 mm bodies end to end (each groove lies inside its half), less the same eight rounds.
const TWO_GROOVES: f64 = 2.0 * 5_626.283_252_89 - 6.348_372_42;
/// The approximation tolerance over the rounds' area (module docs), a regression allowance.
const ALLOW: f64 = 5e-6 * 8.0 * 14.54;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn assert_clean(b: &Brep, what: &str) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert!(
        found.is_clean(),
        "{what}: {:?} undecided {:?}",
        found.list,
        found.undecided
    );
    assert_eq!(found.class, Class::Solid, "{what}");
}

/// The cube `2 half` long, cut to the cylinder, less a torus about z at each of `grooves`.
fn body(half: f64, grooves: &[f64]) -> Brep {
    let doc = Document::default();
    let at = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let cube_at = Frame::new(Point3::new(-10.0, -10.0, -half), Vec3::Z, Vec3::X).unwrap();
    let cube = made::block(&cube_at, [mm(20.0), mm(20.0), mm(2.0 * half)], &doc)
        .unwrap()
        .body;
    let cyl = made::cylinder(&at(-half - 1.0), mm(11.0), mm(2.0 * half + 2.0), &doc)
        .unwrap()
        .body;
    let mut b = with_cx(Proofs::Sample, |cx| {
        boolean(&cube, &cyl, BooleanOp::Intersect, cx)
    })
    .unwrap()
    .body;
    for &z in grooves {
        let ring = made::torus(&at(z), mm(12.0), mm(5.0), &doc).unwrap().body;
        b = with_cx(Proofs::Sample, |cx| {
            boolean(&b, &ring, BooleanOp::Subtract, cx)
        })
        .unwrap()
        .body;
    }
    b
}

/// The rim arcs on the cube's faces: the edges between the torus and a plane.
fn flat_rim_edges(b: &Brep) -> Vec<EdgeId> {
    let edges_of = |pick: &dyn Fn(&Surface) -> bool| -> BTreeSet<EdgeId> {
        b.faces()
            .filter(|f| pick(f.surface()))
            .flat_map(|f| f.uses().map(|u| u.record().edge).collect::<Vec<_>>())
            .collect()
    };
    let torus = edges_of(&|s| matches!(s, Surface::Torus(_)));
    let flat = edges_of(&|s| matches!(s, Surface::Plane(_)));
    torus.intersection(&flat).copied().collect()
}

/// The curve of `e` at its interval's fraction `s`, and its uses' points on their faces
/// there, each with the use's recorded bound and whether the pcurve is in the face's domain.
fn read(b: &Brep, e: EdgeId, s: f64) -> (Point3, Vec<(Point3, f64, bool)>) {
    let e = b.edge(e).unwrap();
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        panic!("a collapsed edge");
    };
    let t = interval.min() + s * (interval.max() - interval.min());
    let on = e
        .uses()
        .map(|u| {
            let UseGeom::Pcurve { curve, .. } = &u.record().geom else {
                panic!("a point use");
            };
            let (surface, uv) = (u.face().surface(), curve.point(t));
            let d = surface.domain();
            let inside = |d: ParamDomain, t: f64| match d {
                ParamDomain::Bounded(e) => e.min() <= t && t <= e.max(),
                _ => true,
            };
            let held = inside(d.u, uv.x) && inside(d.v, uv.y);
            (
                surface.point(uv),
                u.bound().map_or(0.0, |r| r.acc.length().mm()),
                held,
            )
        })
        .collect();
    (curve.point(t), on)
}

/// Each end of a torus rail, at `z` for each of `rims`: a vertex within the resolution of the
/// place (module docs), every edge there ending as near it, one of them the round's cut by the
/// cylinder. A cut that stops where it touches the rim is 2.0e-5 off. The cut's uses hold
/// their recorded bounds on the surfaces the faces have, inside their domains, and its edge
/// its accuracy.
fn run_outs(b: &Brep, rims: &[f64], what: &str) {
    let (n, near) = (9.0 * 11.0 / 10.8, 1e-5);
    let t = (121.0_f64 - n * n).sqrt();
    for &z in rims {
        for (x, y) in [(n, t), (t, n)] {
            for (i, j) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
                let want = Point3::new(i * x, j * y, z);
                let v = b
                    .vertices()
                    .min_by(|a, b| {
                        let d = |p: Point3| p.distance(want);
                        d(a.point()).total_cmp(&d(b.point()))
                    })
                    .unwrap();
                let off = v.point().distance(want);
                assert!(off < near, "{what}: {want:?} is {off:e} from a vertex");
                let mut cuts = 0;
                for e in v.edges() {
                    let ends = [0.0, 1.0].map(|s| read(b, e.id(), s).0.distance(want));
                    let off = ends[0].min(ends[1]);
                    assert!(off < near, "{what}: an edge at {want:?} ends {off:e} off");
                    let mid = read(b, e.id(), 0.5).0;
                    let on_wall = ((mid.x * mid.x + mid.y * mid.y).sqrt() - 11.0).abs() < near;
                    if !on_wall || (mid.z - z).abs() < 1e-3 {
                        continue;
                    }
                    cuts += 1;
                    let acc = e.accuracy().map_or(1e-5, |r| r.acc.length().mm());
                    for k in 0..=64 {
                        let (p, on) = read(b, e.id(), f64::from(k) / 64.0);
                        for (q, bound, held) in on {
                            // 1e-13: the rounding of the two evaluations at 11 mm
                            let gap = p.distance(q);
                            assert!(gap <= bound + 1e-13, "{what}: {gap:e} over {bound:e}");
                            assert!(gap <= acc + 1e-13, "{what}: {gap:e} over {acc:e}");
                            assert!(held, "{what}: a cut off its face's domain at {p:?}");
                        }
                    }
                }
                assert_eq!(cuts, 1, "{what}: cuts by the cylinder at {want:?}");
            }
        }
    }
}

/// `b`, as `nurbs` (its NURBS twin, the edges picked on the analytic body: the twin keeps
/// ids) or not, `edges` rounded 1 under `proofs`: Full clean, the torus rails ending at
/// `rims`.
fn rounded(b: Brep, edges: Vec<EdgeId>, rims: &[f64], nurbs: bool, proofs: Proofs) -> Brep {
    // the torus's seam meridian (its frame's x axis) splits both arcs on x = 10
    assert_eq!(edges.len(), 10, "{edges:?}");
    let input = if nurbs {
        scx_bodyq::nurbs_twin(&b, &[]).unwrap().body
    } else {
        b
    };
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let what = format!("nurbs {nurbs}, {proofs:?}");
    let out = with_cx(proofs, |cx| {
        blend_with(&input, &[ask], &BlendOptions::default(), cx)
    })
    .unwrap_or_else(|e| panic!("{what}: {e}"))
    .done
    .body;
    assert_clean(&out, &what);
    run_outs(&out, rims, &what);
    out
}

/// The groove's flat arcs rounded: 27 faces and the volume. The pin has 29: it splits the two
/// rounds the torus's seam crosses (docs/12 `seam-split-blend-face`; row PF7705).
fn groove(nurbs: bool, proofs: Proofs) -> f64 {
    let b = body(10.0, &[0.0]);
    let edges = flat_rim_edges(&b);
    let rim = 24.0_f64.sqrt();
    let out = rounded(b, edges, &[rim, -rim], nurbs, proofs);
    assert_eq!(out.faces().count(), 27, "{nurbs} {proofs:?}");
    vol(&out)
}

/// Report a1c50011: the NURBS twin builds, in both proof modes, to the derived volume.
#[test]
fn the_nurbs_twin_s_flat_arcs_round_to_the_derived_volume() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let v = groove(true, proofs);
        assert!((v - TRUTH).abs() < ALLOW, "{proofs:?}: {v}");
    }
}

/// The analytic twin (built on main) to the same volume.
#[test]
fn the_analytic_twin_s_flat_arcs_round_to_the_derived_volume() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let v = groove(false, proofs);
        assert!((v - TRUTH).abs() < ALLOW, "{proofs:?}: {v}");
    }
}

/// The land between two grooves (module docs), both twins in both modes.
#[test]
fn a_land_cut_past_both_its_rims_keeps_both_cuts_on_its_face() {
    let b = body(20.0, &[8.0, -8.0]);
    let edges: Vec<EdgeId> = flat_rim_edges(&b)
        .into_iter()
        .filter(|&e| read(&b, e, 0.5).0.z.abs() < 8.0)
        .collect();
    let rim = 8.0 - 24.0_f64.sqrt();
    let mut faces = BTreeSet::new();
    for nurbs in [false, true] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let out = rounded(b.clone(), edges.clone(), &[rim, -rim], nurbs, proofs);
            faces.insert(out.faces().count());
            let v = vol(&out);
            assert!((v - TWO_GROOVES).abs() < ALLOW, "{nurbs} {proofs:?}: {v}");
        }
    }
    assert_eq!(faces.len(), 1, "{faces:?}");
}
