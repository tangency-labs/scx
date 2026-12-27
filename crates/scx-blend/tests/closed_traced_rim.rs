// Written for solidcorex. Apache-2.0.
//! A closed rim that is one edge with one vertex, or two pieces of one curve (row `PF8288`):
//! what a blend takes off does not depend on how the rim is cut into edges. The slanted rod's
//! rim, an exact ellipse, is in `held_every_station.rs`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_bodyq::faces_at;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Edge, EdgeId, FaceId};
use scx_check::{Class, Findings, Scope, Undecided};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::SsiError;
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn frame(o: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn cylinder(o: [f64; 3], z: Vec3, x: Vec3, r: f64, h: f64) -> Brep {
    with_cx(Proofs::Prove, |cx| {
        scx_make::cylinder(&frame(o, z, x), mm(r), mm(h), cx)
            .unwrap()
            .body
    })
}

fn minus(a: &Brep, b: &Brep) -> Brep {
    with_cx(Proofs::Prove, |cx| {
        boolean(a, b, BooleanOp::Subtract, cx).unwrap().body
    })
}

/// The half-space's block on the `n` side of the plane through `at`, its x along `x`.
fn block_past(at: [f64; 3], n: Vec3, x: Vec3) -> Brep {
    let y = n.cross(x);
    let p = Point3::new(at[0], at[1], at[2]) - x * 100.0 - y * 100.0;
    let f = Frame::new(p, n, x).unwrap();
    with_cx(Proofs::Prove, |cx| {
        scx_make::block(&f, [mm(200.0), mm(200.0), mm(200.0)], cx)
            .unwrap()
            .body
    })
}

/// A shaft of radius 10 along x, its seam toward `x`, with a blind hole of radius 3 down from its
/// top, the hole's seam `seam` degrees from the shaft's axis.
fn drilled(seam: f64, x: Vec3) -> Brep {
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let shaft = cylinder([-20.0, 0.0, 0.0], Vec3::X, x, 10.0, 40.0);
    minus(
        &shaft,
        &cylinder([0.0; 3], Vec3::Z, Vec3::new(c, s, 0.0), 3.0, 20.0),
    )
}

/// A ring (35, 10) cut by the plane z = x + 8, its seam circle toward -y.
fn cut_ring() -> Brep {
    let ring = with_cx(Proofs::Prove, |cx| {
        scx_make::torus(
            &frame([0.0, -35.0, 0.0], Vec3::Z, -Vec3::Y),
            mm(35.0),
            mm(10.0),
            cx,
        )
        .unwrap()
        .body
    });
    let h = 0.5f64.sqrt();
    minus(
        &ring,
        &block_past(
            [0.0, -35.0, 8.0],
            Vec3::new(-h, 0.0, h),
            Vec3::new(h, 0.0, h),
        ),
    )
}

/// The edges between a face `a` takes and one `b` takes.
fn rim(b: &Brep, a: impl Fn(&Surface) -> bool, c: impl Fn(&Surface) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let s: Vec<&Surface> = e.uses().map(|u| u.face().surface()).collect();
            s.iter().any(|s| a(s)) && s.iter().any(|s| c(s))
        })
        .map(Edge::id)
        .collect()
}

fn radius_is(r: f64) -> impl Fn(&Surface) -> bool {
    move |s| matches!(s, Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9)
}

/// `b` with its pieces of a rim joined into one edge at each vertex that carries nothing else.
fn joined(b: &Brep) -> Brep {
    let doc = Document::default();
    let mut draft = b.edit();
    let bare: Vec<_> = b
        .vertices()
        .filter(|v| v.edges().count() == 2)
        .map(scx_brep::Vertex::id)
        .collect();
    for v in bare {
        // a vertex that is the only one of its closed edge has nothing to join
        let _ = draft.join_curves_at_fitting(
            v,
            &doc,
            Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
    }
    draft.finish(&doc).unwrap().0
}

/// How many of `rim`'s edges are closed on one vertex; every one of them is traced.
fn closed(b: &Brep, rim: &[EdgeId]) -> usize {
    let edges = || rim.iter().map(|&e| b.edge(e).unwrap());
    assert!(edges().all(|e| e.accuracy().is_some()), "a rim not traced");
    edges().filter(|e| e.ends()[0] == e.ends()[1]).count()
}

/// Blends `rim` by `size` on `b`, as made or on NURBS images, under Prove and Sample: Full clean,
/// `truth` mm3 taken off.
///
/// The bound: a foot lies within the zone (1e-5) of its place, which moves a section's area by at
/// most the size `d` times the zone, along a rim `length` long.
fn takes_off(what: &str, b: &Brep, rim: &[EdgeId], length: f64, blended: (f64, Size, f64)) {
    let open = taken_off(what, b, rim, length, blended);
    let open: Vec<_> = open.iter().map(|(what, _, r)| (what, r)).collect();
    assert!(open.is_empty(), "{open:#?}");
}

/// [`takes_off`] but for the bodies whose check leaves something undecided, which it returns with
/// that: nothing is found wrong.
fn taken_off(
    what: &str,
    b: &Brep,
    rim: &[EdgeId],
    length: f64,
    blended: (f64, Size, f64),
) -> Vec<(String, Brep, Findings)> {
    let mut open = Vec::new();
    let (d, size, truth) = blended;
    let section = match size {
        Size::Chamfer(_) => Section::Chord,
        _ => Section::Circle,
    };
    let before = vol(b);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let what = format!("{what} {proofs:?} {section} {d}");
        let ask = BlendAsk {
            edges: rim.to_vec(),
            size: size.clone(),
            section,
        };
        let out = with_cx(proofs, |cx| blend(b, &[ask], cx))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .done
            .body;
        let r = with_cx(proofs, |cx| {
            scx_check::check(&out, cx, Scope::Full).unwrap()
        });
        assert_eq!(r.class, Class::Solid, "{what}: {r:?}");
        assert!(r.list.is_empty(), "{what}: {r:?}");
        let off = before - vol(&out);
        let miss = off - truth;
        assert!(miss.abs() < d * 1e-5 * length, "{what}: {off} ({miss:+e})");
        if !r.is_clean() {
            open.push((what, out, r));
        }
    }
    open
}

fn chamfer(truth: f64) -> (f64, Size, f64) {
    (0.3, Size::Chamfer(Chamfer::Equal(mm(0.3))), truth)
}

/// A blind hole's mouth in a round shaft is one traced edge with one vertex, wherever the hole's
/// seam is, and the angle between its walls runs from 72.5 to 90 degrees. The volumes are integrals
/// round the rim, 18.960156 long: of the sections square to it, each foot 0.3 of arc along its wall,
/// and for the round of the sections square to the ball's centre curve, each with its moment
/// times the curve's curvature. One ball for the whole rim takes off 0.659922 for the chamfer.
/// It is asked on the NURBS image too, both walls nets.
/// With the seam at 0 the rim's vertex is on a knot line of that image, half a turn from its seam,
/// and the section there runs along the line (row `PF8352`).
#[test]
fn a_drilled_shafts_mouth_is_blended_at_the_size_asked_wherever_its_vertex_is() {
    for seam in [0.0, 37.0] {
        let b = drilled(seam, -Vec3::Z);
        let mouth = rim(&b, radius_is(3.0), radius_is(10.0));
        assert_eq!((mouth.len(), closed(&b, &mouth)), (1, 1));
        let what = format!("seam {seam}");
        let blends = [
            chamfer(0.866_824_107),
            (0.5, Size::Radius(mm(0.5)), 1.635_978_260),
        ];
        for blended in blends {
            takes_off(&what, &b, &mouth, 18.960_156, blended.clone());
            let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
            let net = |s: &Surface| matches!(s, Surface::Nurbs(_));
            let nets = rim(&twin, net, net);
            assert!(nets.contains(&mouth[0]), "a wall is no net");
            takes_off(
                &format!("{what} on nets"),
                &twin,
                &mouth,
                18.960_156,
                blended,
            );
        }
    }
}

/// The hole's seam a hair off the plane through the shaft's axis (row `PF8755`): the section through
/// the mouth's vertex meets the hole's wall beside the seam, by `d` times the rim's lean there. More
/// than the zone off (1.6e-5 for 0.3 at 0.01 degrees) and less than the reach two rails' ends are one
/// within (2e-5 and the run's bound), the seam was ended at that foot: refused `SeamUndecided`,
/// `FaceWraps` with the seam on the other side, or `EdgeEndOffVertex`. It ends where the rail
/// crosses it, and the body is the one of a seam elsewhere: the same volume.
#[test]
fn a_mouth_whose_holes_seam_is_a_hair_beside_the_section_is_blended_as_elsewhere() {
    let sizes = [
        (
            0.02,
            (0.1, Size::Chamfer(Chamfer::Equal(mm(0.1))), 0.094_222_086),
        ),
        (0.01, chamfer(0.866_824_107)),
        (-0.01, chamfer(0.866_824_107)),
        (0.01, (0.5, Size::Radius(mm(0.5)), 1.635_978_260)),
        // within the zone: the seam ends at the foot
        (0.005, chamfer(0.866_824_107)),
    ];
    let mut open = Vec::new();
    for (seam, blended) in sizes {
        let b = drilled(seam, -Vec3::Z);
        let mouth = rim(&b, radius_is(3.0), radius_is(10.0));
        assert_eq!((mouth.len(), closed(&b, &mouth)), (1, 1));
        let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for (kind, body) in [("made", &b), ("on nets", &twin)] {
            let what = format!("seam {seam} {kind}");
            open.extend(taken_off(&what, body, &mouth, 18.960_156, blended.clone()));
        }
    }
    // the round on two nets under Prove: right, and the check does not resolve where the round and
    // the hole's wall meet, over less than the zone (row PF9712)
    let [(what, out, r)] = open.as_slice() else {
        let open: Vec<_> = open.iter().map(|(what, _, r)| (what, r)).collect();
        panic!("{open:#?}");
    };
    assert_eq!(what, "seam 0.01 on nets Prove circle 0.5");
    let role = |f: FaceId| {
        let at = |x: f64, y: f64, z: f64| {
            let p = Point3::new(x, y, z);
            let on = faces_at(out, p, &mut Budget::unlimited(), &Stop::new()).unwrap();
            on.iter().any(|&(_, g)| g == f)
        };
        // the shaft's ends and the hole's floor are the planes; what is left is the round
        match () {
            () if at(0.0, 3.0, 5.0) => "hole",
            () if at(0.0, 0.0, -10.0) => "shaft",
            () if at(0.0, 0.0, 0.0) || at(-20.0, 0.0, 0.0) || at(20.0, 0.0, 0.0) => "plane",
            () => "round",
        }
    };
    let [
        Undecided::SsiRefused {
            a,
            b,
            cause: SsiError::Unresolved { size, .. },
        },
    ] = r.undecided[..]
    else {
        panic!("{:#?}", r.undecided);
    };
    let mut pair = [role(a), role(b)];
    pair.sort_unstable();
    assert_eq!(pair, ["hole", "round"], "{:?}", r.undecided);
    assert!(size.mm() < 1e-5, "{:?}", r.undecided);
}

/// The shaft's own seam runs through the mouth, 5e-11 off the hole's: on the shaft's net the
/// section at the start of one of the mouth's two edges runs along the seam (row `PF8352`; refused
/// `NoSection` before).
#[test]
fn a_mouth_on_the_shafts_own_seam_is_chamfered_on_its_net() {
    let b = drilled(1e-9, Vec3::Z);
    let mouth = rim(&b, radius_is(3.0), radius_is(10.0));
    assert_eq!(mouth.len(), 2);
    let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    takes_off("on nets", &twin, &mouth, 18.960_156, chamfer(0.866_824_107));
}

/// A plane cuts a ring in two rims, each 78.608154 long, their walls 36 to 144 degrees apart. The
/// ring's seam circle leaves one rim in three pieces and the other in one. Both take the size
/// asked, as cut and with the pieces joined into one edge: twice 2.999557093, by the integral of
/// the test above. One ball for each rim of one edge took off 3.625695 as cut and 1.252294 joined.
#[test]
fn a_cut_rings_rims_are_chamfered_alike_in_pieces_and_as_one_edge() {
    let cut = cut_ring();
    let one = joined(&cut);
    for (what, b, edges, whole) in [("as cut", &cut, 4, 1), ("joined", &one, 2, 2)] {
        let rims = rim(
            b,
            |s| matches!(s, Surface::Plane(_)),
            |s| matches!(s, Surface::Torus(_)),
        );
        assert_eq!((rims.len(), closed(b, &rims)), (edges, whole), "{what}");
        takes_off(what, b, &rims, 157.216_309, chamfer(5.999_114_186));
    }
}
