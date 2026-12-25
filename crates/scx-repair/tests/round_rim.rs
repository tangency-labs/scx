// Written for solidcorex. Apache-2.0.
//! Holes whose rim has fewer than three corners, patched by the ring of the isoparametric fill
//! (row PF7479, the pin's #27981): one closed edge round a post cut by a saddle, wherever its
//! seam lies and whichever way its loop runs, on analytic and NURBS walls, under both modes of
//! the cut and of the patch; and three tangent arcs meeting in one corner (the pin's
//! `a_saddle_hole_of_fewer_than_three_corners_is_patched_on_any_count_of_edges`).
#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Draft, EdgeId, RegionId, ShellRecord, UseGeom, VertexId};
use scx_check::Scope;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment};
use scx_repair::{Continuity, Patched, patch_loop};
use scx_stitch::{Want, open_edges, stitch};
use scx_testkit::bodies::made::cylinder;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    under(Proofs::Prove, f)
}

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn volume(b: &Brep) -> f64 {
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

/// `body`'s faces but the one the closure names, each its own sheet, stitched open.
fn without(body: &Brep, leave: impl Fn(&scx_brep::Face<'_>) -> bool) -> Brep {
    let d = Document::default();
    let mut sheets = Vec::new();
    for f in body.faces().filter(|f| !leave(f)) {
        let mut dr = Draft::new();
        let shell = dr.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let mut vs: BTreeMap<VertexId, VertexId> = BTreeMap::new();
        let mut es: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
        let mut rec = f.record().clone();
        for u in rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
            let e = u.edge;
            if let Some(&x) = es.get(&e) {
                u.edge = x;
                continue;
            }
            let mut g = body.edge(e).unwrap().geometry().clone();
            for end in &mut g.ends {
                let v = *end;
                *end = *vs.entry(v).or_insert_with(|| {
                    dr.add_vertex(body.vertex(v).unwrap().record().clone())
                        .unwrap()
                });
            }
            let x = dr.add_edge(g).unwrap();
            es.insert(e, x);
            u.edge = x;
        }
        rec.sides = [shell, shell];
        dr.add_face(rec).unwrap();
        sheets.push(dr.finish(&d).map_err(|u| u.cause).unwrap().0);
    }
    let refs: Vec<&Brep> = sheets.iter().collect();
    with_cx(|cx| stitch(&refs, Want::Sheets, cx))
        .unwrap()
        .done
        .body
}

/// `prism`'s top cut by a cylinder of radius `r` along x at the height `axis` (its foot, below
/// the prism, where `axis` is negative): the cut solid, and it without the cut's face.
fn saddle_cut(prism: &Brep, r: f64, axis: f64, proofs: Proofs) -> (Brep, Brep) {
    let along = Frame::new(
        Point3::new(-60.0, 0.0, axis),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let mm = Length::from_mm;
    let tool = cylinder(&along, mm(r), mm(120.0), &Document::default())
        .unwrap()
        .body;
    let solid = under(proofs, |cx| boolean(prism, &tool, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let open = without(
        &solid,
        |f| matches!(f.surface(), scx_surface::Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9),
    );
    (solid, open)
}

/// A round post of radius 10, 20 high, its seam at `seam` radians.
fn post(seam: f64) -> Brep {
    let base = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(seam.cos(), seam.sin(), 0.0),
    )
    .unwrap();
    let mm = Length::from_mm;
    cylinder(&base, mm(10.0), mm(20.0), &Document::default())
        .unwrap()
        .body
}

fn patched(open: &Brep, g: Continuity, proofs: Proofs) -> Patched {
    let rim = open_edges(open);
    under(proofs, |cx| patch_loop(open, &rim, g, &[], 0.0, cx)).unwrap()
}

/// The largest angle, in degrees, between the patch's tangent plane and the wall's along the
/// rim's edges, read at 200 points an edge from the two faces' own surfaces, but where `beside`
/// says the point is beside a corner of the rim: the walls there have two tangent planes, and no
/// surface meets both.
fn off_tangent(p: &Patched, beside: &dyn Fn(Point3) -> bool) -> f64 {
    let body = &p.done.body;
    let mut worst = 0.0_f64;
    for join in &p.holes[0].joins {
        let at: Vec<_> = body
            .faces()
            .flat_map(|f| f.uses().map(move |u| (f.surface(), u.record())))
            .filter(|(_, u)| u.edge == join.edge)
            .collect();
        assert_eq!(at.len(), 2);
        for i in 0..200 {
            let share = (f64::from(i) + 0.5) / 200.0;
            let read: Vec<(Point3, Vec3)> = at
                .iter()
                .map(|(s, u)| {
                    let UseGeom::Pcurve { curve, interval } = &u.geom else {
                        panic!("a rim is a curve");
                    };
                    let uv = curve.point(interval.min() + interval.length() * share);
                    let n = s.normal(uv, [Approach::Above; 2]).unwrap();
                    (s.point(uv), Vec3::from(n))
                })
                .collect();
            assert!(read[0].0.distance(read[1].0) < 1e-4, "{read:?}");
            if beside(read[0].0) {
                continue;
            }
            worst = worst.max(read[0].1.cross(read[1].1).length().min(1.0).asin());
        }
    }
    worst.to_degrees()
}

/// The angle, in degrees, a fill may stand off its walls by its own spec.
const FILL_ANGLE: f64 = 0.05;

/// The patched body is a clean solid by the full check, tangent to its wall within `most`
/// degrees (but `beside` a corner, [`off_tangent`]); its volume.
fn sound(name: &str, p: &Patched, most: f64, beside: &dyn Fn(Point3) -> bool) -> f64 {
    let findings = with_cx(|cx| scx_check::check(&p.done.body, cx, Scope::Full)).unwrap();
    assert!(findings.is_clean(), "{name}: {findings:?}");
    let v = volume(&p.done.body);
    let off = off_tangent(p, beside);
    println!(
        "{name}: {v:.4} mm3, {off:.2e} deg, fill {:?}",
        p.holes[0].fill
    );
    assert!(off <= most, "{name}: {off} deg off the wall");
    v
}

/// The most a patch of a rim with no corner may stand off its wall, in degrees: the pin's patches
/// of the same rims stand at most 7.1e-4 off.
const ROUND: f64 = 1e-3;

const SEAMS: [f64; 5] = [0.0, 0.3, 0.6131, 0.785, 1.2];

/// One closed rim at each seam, cut and patched as asked.
fn at_every_seam(cut: Proofs, patch: Proofs) {
    for seam in SEAMS {
        let (solid, open) = saddle_cut(&post(seam), 30.0, 45.0, cut);
        let v = sound(
            &format!("{cut:?} {patch:?} {seam}"),
            &patched(&open, Continuity::G1, patch),
            ROUND,
            &|_| false,
        );
        // The walls run on into a dome over the saddle (the pin's test).
        assert!(v > volume(&solid), "{seam}: {v}");
    }
}

#[test]
fn a_round_rim_is_patched_at_any_seam() {
    at_every_seam(Proofs::Prove, Proofs::Prove);
}

#[test]
fn a_round_rim_is_patched_at_any_seam_under_sample() {
    at_every_seam(Proofs::Prove, Proofs::Sample);
}

#[test]
fn a_round_rim_cut_under_sample_is_patched_at_any_seam() {
    at_every_seam(Proofs::Sample, Proofs::Prove);
}

#[test]
fn a_round_rim_cut_and_patched_under_sample_is_patched_at_any_seam() {
    at_every_seam(Proofs::Sample, Proofs::Sample);
}

/// The same cut in the post's foot, its loop run the other way round, and the post's wall held
/// as a net.
#[test]
fn a_round_rim_is_patched_run_the_other_way_and_on_a_net() {
    for seam in SEAMS {
        let (_, foot) = saddle_cut(&post(seam), 30.0, -25.0, Proofs::Prove);
        sound(
            &format!("foot {seam}"),
            &patched(&foot, Continuity::G1, Proofs::Prove),
            ROUND,
            &|_| false,
        );
        let (_, open) = saddle_cut(&post(seam), 30.0, 45.0, Proofs::Prove);
        let net = scx_bodyq::nurbs_twin(&open, &[]).unwrap().body;
        sound(
            &format!("net {seam}"),
            &patched(&net, Continuity::G1, Proofs::Prove),
            ROUND,
            &|_| false,
        );
    }
}

/// A half circle of radius 10 and two arcs of radius 20 that meet it smoothly and each other in
/// one corner.
#[test]
fn a_rim_of_three_arcs_and_one_corner_is_patched() {
    let at = |x: f64, y: f64| Point2::new(x, y);
    let low = at(0.0, -20.0 * (core::f64::consts::PI / 3.0).sin());
    let region = Region::new(
        vec![
            Segment::arc(at(0.0, 0.0), at(10.0, 0.0), at(-10.0, 0.0), Sense::Forward),
            Segment::arc(at(10.0, 0.0), at(-10.0, 0.0), low, Sense::Forward),
            Segment::arc(at(-10.0, 0.0), low, at(10.0, 0.0), Sense::Forward),
        ],
        Vec::new(),
        Document::default().resolution(),
    )
    .unwrap();
    let up = scx_make::Span::new(Length::ZERO, Length::from_mm(30.0));
    let prism = with_cx(|cx| scx_make::extrude(&region, &Frame::WORLD, up, cx))
        .unwrap()
        .body;
    let (solid, open) = saddle_cut(&prism, 40.0, 62.0, Proofs::Prove);
    let cut = volume(&solid);
    // The rim is about 73 mm round, a side of the ring a quarter of it, and G1 is asked past 0.15
    // of a side from the corner: 2.8 mm.
    let beside = |p: Point3| (p.x - low.x).hypot(p.y - low.y) < 3.0;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        // Spanned G0, the rim holds about what the saddle did (the pin's test).
        let flat = volume(&patched(&open, Continuity::G0, proofs).done.body);
        assert!((flat - cut).abs() <= 0.02 * cut, "{flat} against {cut}");
        let v = sound(
            &format!("three arcs {proofs:?}"),
            &patched(&open, Continuity::G1, proofs),
            FILL_ANGLE,
            &beside,
        );
        assert!(v > cut, "{v} against {cut}");
    }
}
