// Written for solidcorex. Apache-2.0.
//! The mouth of a cross hole in a round bar, chamfered, then an edge of the chamfer rounded, with the
//! seams of the hole and of the bar in many places (issue 2892). The solid doesn't depend on where
//! either seam lies.
//!
//! A bar of radius 14 along x, 60 long, less a hole of radius 5 along z through its axis. The upper
//! mouth is chamfered by 1.5 and the chamfer's outer or inner edge rounded by 0.7.
//!
//! The chamfer's face is a blend whose points are its net's, and its seam begins where the hole's
//! does. Square to the edge, as in the two planes of symmetry, the rail on it closes at the edge's
//! own parameter. Anywhere else it meets the seam earlier or later: refused (`geom_rail_at_seam`,
//! `blend_rib`) while only a plain NURBS face was unrolled across its seam.
//!
//! The volumes are those of the seams in the planes of symmetry, which were built before.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, NoItems, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId, Origin};
use scx_check::{Class, Scope, Undecided};
use scx_num::budget::Stop;
use scx_num::fmath::{atan2, cos, sin};
use scx_surface::blend::Section;

use crate::sc::{SEAM_ANGLE, edge_at, frame, mm, vol};

const BAR: f64 = 14.0;
const OUTER: f64 = 35_824.422_816;
const INNER: f64 = 35_824.666_466;

/// A hole of radius `r`, its axis at `y`, its mouth chamfered by `chamfer` and rounded by `round`.
#[derive(Debug, Clone, Copy)]
struct Mouth {
    r: f64,
    y: f64,
    chamfer: f64,
    round: f64,
}

const MOUTH: Mouth = Mouth {
    r: 5.0,
    y: 0.0,
    chamfer: 1.5,
    round: 0.7,
};

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn blended(
    body: &Brep,
    edges: Vec<EdgeId>,
    size: Size,
    section: Section,
    proofs: Proofs,
) -> Result<Done<NoItems>, InsertError> {
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    under(proofs, |cx| {
        blend_with(body, &[ask], &BlendOptions::default(), cx).map(|b| b.done)
    })
}

/// The chamfered bar, all of it made under `proofs`, the hole's seam at `hole` degrees from the bar's
/// axis and the bar's at `bar` from +y, the chamfer's faces, and a point on its outer and on its
/// inner edge.
fn chamfered(
    m: Mouth,
    [hole, bar]: [f64; 2],
    proofs: Proofs,
) -> (Brep, Vec<FaceId>, [[f64; 3]; 2]) {
    let (h, b) = (hole.to_radians(), bar.to_radians());
    let along = frame([-30.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, cos(b), sin(b)]);
    let down = frame([0.0, m.y, 0.0], [0.0, 0.0, 1.0], [cos(h), sin(h), 0.0]);
    let body = under(proofs, |cx| {
        let bar = scx_make::cylinder(&along, mm(BAR), mm(60.0), cx).unwrap();
        let hole = scx_make::cylinder(&down, mm(m.r), mm(30.0), cx).unwrap();
        boolean(&bar.body, &hole.body, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    // in the plane x = 0, on the side toward -y
    let y = m.y - m.r;
    let z = (BAR * BAR - y * y).sqrt();
    // where the bar's seam parts the mouth's rim, both its pieces are picked
    let far = m.y + m.r;
    let mut mouth = vec![
        edge_at(&body, [0.0, y, z]),
        edge_at(&body, [0.0, far, (BAR * BAR - far * far).sqrt()]),
    ];
    mouth.sort_unstable();
    mouth.dedup();
    let size = Size::Chamfer(Chamfer::Equal(mm(m.chamfer)));
    let done = blended(&body, mouth.clone(), size, Section::Chord, proofs).unwrap();
    let chamfer = made_along(&done, &mouth);
    assert!(!chamfer.is_empty());
    let t = atan2(z, y) + m.chamfer / BAR;
    let outer = [0.0, BAR * cos(t), BAR * sin(t)];
    (done.body, chamfer, [outer, [0.0, y, z - m.chamfer]])
}

/// The faces of `done` made along one of `edges` of the body it was made from.
fn made_along(done: &Done<NoItems>, edges: &[EdgeId]) -> Vec<FaceId> {
    let faces = done.body.faces().map(scx_brep::Face::id);
    let along = |f: &FaceId| {
        let origins = done.changes.faces.origins(*f);
        origins.is_some_and(|o| edges.iter().any(|e| o.contains(Origin::Edge(*e))))
    };
    faces.filter(along).collect()
}

fn rounded(
    body: &Brep,
    at: [f64; 3],
    m: Mouth,
    proofs: Proofs,
) -> Result<Done<NoItems>, InsertError> {
    let size = Size::Radius(mm(m.round));
    blended(body, vec![edge_at(body, at)], size, Section::Circle, proofs)
}

fn rounds(m: Mouth, want: [f64; 2], seams: &[[f64; 2]]) {
    for &seam in seams {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (body, chamfer, at) = chamfered(m, seam, proofs);
            for (p, want) in at.into_iter().zip(want) {
                let tag = format!("seams {seam:?}, {proofs:?}, {want}");
                let done = rounded(&body, p, m, proofs).unwrap_or_else(|e| panic!("{tag}: {e}"));
                let round = made_along(&done, &[edge_at(&body, p)]);
                let left: Vec<FaceId> = (chamfer.iter())
                    .flat_map(|f| done.changes.faces.kept(*f))
                    .collect();
                assert!(!round.is_empty() && !left.is_empty(), "{tag}");
                let got = done.body;
                let v = vol(&got);
                assert!((v - want).abs() < 1e-9 * want, "{tag}: {v}");
                let report = under(proofs, |cx| {
                    scx_check::check(&got, cx, Scope::Full).unwrap()
                });
                // proved routes only: whether the chamfer and the round meet off their shared
                // edge is left open at some seams, as it was where these were built before. No
                // other pair may be
                let theirs = |a: &FaceId, b: &FaceId| left.contains(a) && round.contains(b);
                let open = usize::from(matches!(proofs, Proofs::Prove));
                assert!(
                    report.list.is_empty()
                        && report.undecided.len() <= open
                        && (report.undecided.iter())
                            .all(|u| matches!(u, Undecided::SsiRefused { a, b, .. }
                                if theirs(a, b) || theirs(b, a)))
                        && report.class == Class::Solid,
                    "{tag}: {report:?}"
                );
            }
        }
    }
}

/// The hole's seam in the planes of symmetry, where the rail closes with the edge.
#[test]
fn a_chamfer_s_edges_are_rounded_with_the_hole_s_seam_in_a_plane_of_symmetry() {
    rounds(
        MOUTH,
        [OUTER, INNER],
        &[[0.0, 0.0], [0.0, 200.0], [90.0, 0.0], [180.0, 200.0]],
    );
}

/// The hole's seam elsewhere, where the rail meets the chamfer's seam apart from the edge.
#[test]
fn a_chamfer_s_edges_are_rounded_with_the_hole_s_seam_anywhere() {
    rounds(
        MOUTH,
        [OUTER, INNER],
        &[[45.0, 0.0], [45.0, 200.0], [137.0, 90.0], [200.0, 0.0]],
    );
}

/// Both seams where `SolidCraft` puts a cylinder's.
#[test]
fn a_chamfer_s_edges_are_rounded_with_the_seams_where_solidcraft_puts_them() {
    let seam = SEAM_ANGLE.to_degrees();
    rounds(MOUTH, [OUTER, INNER], &[[seam, seam], [seam, 0.0]]);
}

/// The bar's seam along the top, through the mouth, so that the edge comes in pieces.
#[test]
fn a_chamfer_s_edges_are_rounded_with_the_bar_s_seam_through_the_mouth() {
    let seam = SEAM_ANGLE.to_degrees();
    let seams = [[35.128, 90.0], [seam, 90.0], [45.0, 90.0], [70.25, 90.0]];
    rounds(MOUTH, [OUTER, INNER], &seams);
}

/// A chamfer and a round a third as large, whose rail meets the chamfer's seam a rounding short of
/// where the edge closes.
#[test]
fn a_small_chamfer_s_edges_are_rounded_with_the_hole_s_seam_in_a_plane_of_symmetry() {
    let small = Mouth {
        chamfer: 0.5,
        round: 0.2,
        ..MOUTH
    };
    rounds(small, [35_859.357_236, 35_859.363_045], &[[0.0, 0.0]]);
}
