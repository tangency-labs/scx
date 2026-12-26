// Written for solidcorex. Apache-2.0.

//! Row `PF2742`: a closed NURBS support's own cut meeting a chain at a joint is unrolled for a
//! link only where the cut leans back along that link, so its rail meets the cut before the
//! joint. A cut square to the chain at the joint is met by the rails at the joint's own
//! section, and the support keeps its own surface (review btg-review-2's drum and roof). A chamfer
//! whose two pieces run on across the cut is joined there afterwards, over the unrolled side
//! (rows PF7705 and PF9123).

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_bodyq::{ChainAngles, faces_at, pick_at, tangent_edge_chain};
use scx_boolean::{BooleanOp, Tool, boolean_with, split_faces};
use scx_brep::op::{Cx, MergeFaces, PlainCx, Scratch, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, Entity, EntityKind};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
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

/// A cylinder of radius `r` and height `h` on `at`, its seam at `seam_deg` about z.
fn cyl(at: Point3, r: f64, h: f64, seam_deg: f64) -> Brep {
    let a = seam_deg.to_radians();
    let (s, c) = fmath::sin_cos(a);
    let f = Frame::new(at, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    made::cylinder(&f, mm(r), mm(h), &Document::default())
        .unwrap()
        .body
}

fn block_at(f: &Frame, size: [f64; 3]) -> Brep {
    made::block(f, size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn subtract(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| {
        boolean_with(
            a,
            b,
            BooleanOp::Subtract,
            MergeFaces::AcrossOperandEdges,
            cx,
        )
    })
    .unwrap()
    .body
}

/// Every full-turn cylinder face replaced by its NURBS image over one turn, with no period:
/// a closed NURBS face whose cut is the cylinder's seam.
fn nurbs_side(b: &Brep) -> Brep {
    let mut draft = b.clone().into_draft();
    for face in b.faces() {
        if let Surface::Cylinder(_) = face.surface() {
            let turn = face.surface().domain().u.period().unwrap();
            let bx = face.uv_box().unwrap();
            assert!(bx.max().x - bx.min().x >= turn - 1e-9, "a full turn");
            let u0 = if bx.min().x.abs() < 1e-9 {
                0.0
            } else {
                bx.min().x
            };
            let over = Extent2d::from_bounds(u0, bx.min().y, u0 + turn, bx.max().y).unwrap();
            let image = face.surface().to_nurbs(&over).unwrap();
            draft.face_mut(face.id()).unwrap().surface = Surface::Nurbs(Arc::new(image));
        }
    }
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The tangent chain through the edges nearest `points`.
fn chain_at(body: &Brep, points: &[Point3]) -> Vec<EdgeId> {
    let found = pick_at(
        body,
        points,
        EntityKind::Edge,
        mm(1e-4),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let edges: Vec<EdgeId> = found
        .iter()
        .map(|near| {
            match near
                .iter()
                .min_by(|a, b| a.distance.total_cmp(&b.distance))
                .map(|n| n.entity)
            {
                Some(Entity::Edge(e)) => e,
                other => panic!("no edge: {other:?}"),
            }
        })
        .collect();
    let mut chain = tangent_edge_chain(
        body,
        &edges,
        &[],
        ChainAngles::one(2f64.to_radians()),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    chain.edges.sort_unstable();
    chain.edges.dedup();
    chain.edges
}

fn blended(
    body: &Brep,
    edges: Vec<EdgeId>,
    size: Size,
    section: Section,
) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    with_cx(|cx| blend(body, &[ask], cx))
}

/// Whether `b` checks Full-clean: a solid, nothing found, nothing undecided.
fn full_clean(b: &Brep) -> bool {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    found.class == Class::Solid && found.list.is_empty() && found.undecided.is_empty()
}

/// A drum of radius 5 and height 10 with a NURBS side, its top split through the axis at
/// `phi` degrees from the side's cut: the rim is two or three links joined on the cut. The
/// rails reach the cut at the joint's own section (the cut runs square to the rim), so the
/// side keeps its own surface and the chamfer is the exact cone, as on main.
#[test]
fn a_rim_chamfer_joined_on_its_sides_cut_keeps_the_side_whole() {
    let (rr, h, d) = (5.0, 10.0, 1.0);
    let want = PI * rr * rr * h - 2.0 * PI * (rr - d / 3.0) * d * d / 2.0;
    for phi in [0.0_f64, 1.0, 5.0, 30.0, 90.0] {
        let a = phi.to_radians();
        let drum = cyl(Point3::ORIGIN, rr, h, 0.0);
        let on = faces_at(
            &drum,
            p(1.0, 1.5, h),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let top = on.first().unwrap().1;
        let tool = Surface::Plane(Plane::new(
            Frame::new(
                p(0.0, 0.0, h),
                Vec3::new(-fmath::sin_cos(a).0, fmath::sin_cos(a).1, 0.0),
                Vec3::Z,
            )
            .unwrap(),
        ));
        let split = with_cx(|cx| split_faces(&drum, &[top], &[Tool::Surface(&tool)], cx))
            .unwrap()
            .body;
        let body = nurbs_side(&split);
        let y = rr * 0.75f64.sqrt();
        let rim = chain_at(&body, &[p(-2.5, y, h), p(-2.5, -y, h)]);
        let made = blended(
            &body,
            rim,
            Size::Chamfer(Chamfer::Equal(mm(d))),
            Section::Chord,
        )
        .unwrap_or_else(|e| panic!("phi {phi}: {e:?}"));
        let b = &made.done.body;
        assert!(full_clean(b), "phi {phi}");
        let v = vol(b);
        assert!(
            ((v - want) / want).abs() < 1e-9,
            "phi {phi}: {v} against {want}"
        );
    }
}

/// A cylinder of radius 5 to z 12 under a ridge roof falling 0.6 each way from z 8 over
/// y = 0, its side a NURBS face whose cut runs down from the ridge (seam at 90 degrees).
fn roof() -> Brep {
    nurbs_side(&plain_roof())
}

/// The roof with the cylinder itself for its side.
fn plain_roof() -> Brep {
    let mut b = cyl(Point3::ORIGIN, 5.0, 12.0, 90.0);
    for sign in [1.0, -1.0] {
        let n = Vec3::new(0.0, sign * 0.6, 1.0)
            .normalized()
            .unwrap()
            .as_vec();
        let yv = n.cross(Vec3::X).normalized().unwrap().as_vec();
        let o = p(0.0, 0.0, 8.0) - Vec3::X * 20.0 - yv * 20.0;
        let f = Frame::new(o, n, Vec3::X).unwrap();
        b = subtract(&b, &block_at(&f, [40.0, 40.0, 20.0]));
    }
    b
}

/// The roof's rim, both links.
fn roof_rim(body: &Brep) -> Vec<EdgeId> {
    let (x, y) = (-2.5, 5.0 * 0.75f64.sqrt());
    let z = 8.0 - 0.6 * y;
    chain_at(body, &[p(x, y, z), p(x, -y, z)])
}

/// The roof's side cut stands square to the rim's chain at the ridge's joint, so the rails
/// meet it at the joint's own section and nothing is unrolled: the round of 1 refuses as on
/// main, or builds Full-clean, never a body with Full undecided along the cut.
#[test]
fn a_rim_round_under_a_ridge_on_the_sides_cut_is_never_built_undecided() {
    let body = roof();
    if let Ok(made) = blended(
        &body,
        roof_rim(&body),
        Size::Radius(mm(1.0)),
        Section::Circle,
    ) {
        assert!(full_clean(&made.done.body));
    }
}

/// The roof's rim chamfer of 1 goes on as one face past the side's cut under Prove too (row
/// PF9123): 6 faces, Full clean, the volume of the roof whose side is the cylinder itself. Its
/// rails are traced over the side unrolled across the cut, and it says so (`TraceAtSeam`) beside
/// the `ChamferAlong` it owes with or without the cut.
#[test]
fn a_rim_chamfer_under_a_ridge_goes_on_past_the_sides_cut() {
    let size = Size::Chamfer(Chamfer::Equal(mm(1.0)));
    let made = |body: &Brep| {
        blended(body, roof_rim(body), size.clone(), Section::Chord)
            .unwrap()
            .done
            .body
    };
    let b = &made(&roof());
    assert!(full_clean(b));
    assert_eq!(b.faces().count(), 6);
    let kinds: Vec<String> = sampled_warnings(b)
        .into_iter()
        .map(|w| format!("{:?}", w.kind))
        .collect();
    for owed in ["TraceAtSeam", "ChamferAlong"] {
        assert!(kinds.iter().any(|k| k.contains(owed)), "{owed}: {kinds:?}");
    }
    let (net, plain) = (vol(b), vol(&made(&plain_roof())));
    assert!((net - plain).abs() < 5e-5, "{net} vs {plain}");
}

/// The same under Sample (row PF7705): the chamfer beside the cut is one face past it, 6 as for the
/// proved body, and the solid is the same.
#[test]
fn a_sampled_rim_chamfer_goes_on_past_the_sides_cut() {
    let body = roof();
    let ask = BlendAsk {
        edges: roof_rim(&body),
        size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
        section: Section::Chord,
    };
    let doc = Document::default();
    let mut settings = scx_brep::op::Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut of = |proofs| {
        settings.proofs = proofs;
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
        blend(&body, std::slice::from_ref(&ask), &mut cx)
            .unwrap()
            .done
            .body
    };
    let proved = of(scx_num::cert::Proofs::Prove);
    let sampled = of(scx_num::cert::Proofs::Sample);
    assert_eq!((proved.faces().count(), sampled.faces().count()), (6, 6));
    assert!(full_clean(&sampled));
    assert!((vol(&proved) - vol(&sampled)).abs() < 5e-5);
}

/// A cylinder of radius 5 to z 12 under a ridge roof over y = `y0`, z 8, falling `s1` for
/// y > y0 and `s2` below; its side's cut at `seam_deg` about z, the side a NURBS face where
/// `nurbs`.
fn lean_roof(seam_deg: f64, y0: f64, [s1, s2]: [f64; 2], nurbs: bool) -> Brep {
    let mut b = cyl(Point3::ORIGIN, 5.0, 12.0, seam_deg);
    for (s, sign) in [(s1, 1.0), (s2, -1.0)] {
        let n = Vec3::new(0.0, sign * s, 1.0).normalized().unwrap().as_vec();
        let yv = n.cross(Vec3::X).normalized().unwrap().as_vec();
        let o = p(0.0, y0, 8.0) - Vec3::X * 20.0 - yv * 20.0;
        let f = Frame::new(o, n, Vec3::X).unwrap();
        b = subtract(&b, &block_at(&f, [40.0, 40.0, 20.0]));
    }
    if nurbs { nurbs_side(&b) } else { b }
}

/// Row PF2811: an asymmetric roof's rim round of 1 (ridge at y 0.3, slopes 0.3 and 0.9),
/// its side's cut at -10 or -60 degrees, so the round on the steep side runs across the
/// cut and its net is the pin's sampled fit. At the far ridge the two rounds turn, and their
/// mitre ends where their rails cross on the side, tangent to it there: a net off that point
/// by `delta` moves the mitre's end by about `sqrt(2 r delta)`, and the sampled net stood
/// 6.3e-7 off it (a kinked mitre, Full's `Kink`). Each net now takes the exact station
/// where the rails cross: the body is Full-clean, its volume the periodic side's.
#[test]
fn a_turned_rim_round_across_the_sides_cut_meets_its_mitre_on_both_nets() {
    let (y0, slopes) = (0.3, [0.3, 0.9]);
    let rim = |b: &Brep| {
        let (x, y) = (-2.5, 5.0 * 0.75f64.sqrt());
        chain_at(
            b,
            &[
                p(x, y, 8.0 - slopes[0] * (y - y0)),
                p(x, -y, 8.0 - slopes[1] * (y + y0)),
            ],
        )
    };
    let round = |b: &Brep| blended(b, rim(b), Size::Radius(mm(1.0)), Section::Circle);
    let truth = {
        let b = lean_roof(90.0, y0, slopes, false);
        vol(&round(&b).unwrap().done.body)
    };
    for seam in [-10.0, -60.0] {
        let b = lean_roof(seam, y0, slopes, true);
        let made = round(&b).unwrap_or_else(|e| panic!("seam {seam}: {e:?}"));
        let body = &made.done.body;
        assert!(full_clean(body), "seam {seam}");
        let v = vol(body);
        assert!(
            ((v - truth) / truth).abs() < 1e-7,
            "seam {seam}: {v} against {truth}"
        );
    }
}

/// Row PF2811: a symmetric roof's rim round, its side's cut at `seam` degrees. A flat roof
/// (slopes 0.05) under a round of 1 cut at -90: the rails cross a few ulps (3e-15) from the
/// trace's own end knot, and a station there beside the knot left a sliver span whose normal
/// stood 0.05 off the support's, so the mitre's march declined (`Mitre` refused); the
/// station is now that knot. A steep roof (0.6) under a round of 0.5 cut at -85: the check's
/// ask of the two rounds at the ridge met the corner seed 3e-5 short of the rim and then
/// stalled exiting at it (Full undecided, `Stalled`); the walk now ends there. Both bodies
/// are Full-clean, their volumes the periodic side's.
#[test]
fn a_turned_rim_round_whose_crossing_sits_on_a_knot_or_a_corner_seed_is_full_clean() {
    for (slope, r, seam) in [(0.05, 1.0, -90.0), (0.6, 0.5, -85.0)] {
        let slopes = [slope, slope];
        let rim = |b: &Brep| {
            let (x, y) = (-2.5, 5.0 * 0.75f64.sqrt());
            chain_at(b, &[p(x, y, 8.0 - slope * y), p(x, -y, 8.0 - slope * y)])
        };
        let round = |b: &Brep| blended(b, rim(b), Size::Radius(mm(r)), Section::Circle);
        let truth = {
            let b = lean_roof(90.0, 0.0, slopes, false);
            vol(&round(&b).unwrap().done.body)
        };
        let b = lean_roof(seam, 0.0, slopes, true);
        let made = round(&b).unwrap_or_else(|e| panic!("seam {seam}: {e:?}"));
        let body = &made.done.body;
        assert!(full_clean(body), "slope {slope} r {r} seam {seam}");
        let v = vol(body);
        assert!(
            ((v - truth) / truth).abs() < 1e-7,
            "slope {slope} r {r} seam {seam}: {v} against {truth}"
        );
    }
}

/// Row PF4882: a symmetric roof's rim chamfer of 1 (slopes 0.6), its side's cut at the
/// ridge's end (seam 0 or 180 degrees). The cut stands at the Turn of the two links, on the
/// side both chamfers run along: it is no side edge between the corner's faces (the pin's
/// corner ring counts it and turns the same), so the turn is mitred across the ridge alone and
/// the cut re-ends where the two rails meet on it. On the NURBS side it leans back along both
/// links, so each rail is traced across it to the mitre (`TraceAtSeam`); on the periodic side
/// nothing is unrolled. Each body is Full-clean, its volume the held
/// chamfer's (the pin keeps one station's offsets, 501.910445313506) within 5e-8 on the periodic
/// side, what its fitted nets are off (3.8e-8 measured), and the sampled trace's 1e-7.
#[test]
fn a_rim_chamfer_whose_sides_cut_is_at_the_ridges_end_mitres_across_the_ridge() {
    // the roof rim's held volume, derived at `chain_wedge_per_run`'s `SEAM_FREE`
    const HELD: f64 = 513.349_070_401;
    let slopes = [0.6, 0.6];
    let rim = |b: &Brep| {
        let (x, y) = (-2.5, 5.0 * 0.75f64.sqrt());
        chain_at(b, &[p(x, y, 8.0 - 0.6 * y), p(x, -y, 8.0 - 0.6 * y)])
    };
    let size = || Size::Chamfer(Chamfer::Equal(mm(1.0)));
    for (seam, nurbs, within) in [
        (0.0, false, 5e-8),
        (180.0, false, 5e-8),
        (0.0, true, 1e-7),
        (180.0, true, 1e-7),
    ] {
        let b = lean_roof(seam, 0.0, slopes, nurbs);
        let made = blended(&b, rim(&b), size(), Section::Chord)
            .unwrap_or_else(|e| panic!("seam {seam} nurbs {nurbs}: {e:?}"));
        let body = &made.done.body;
        assert!(full_clean(body), "seam {seam} nurbs {nurbs}");
        let v = vol(body);
        assert!(
            ((v - HELD) / HELD).abs() < within,
            "seam {seam} nurbs {nurbs}: {v} against {HELD}"
        );
    }
}
