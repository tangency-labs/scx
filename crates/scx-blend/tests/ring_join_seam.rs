// Written for solidcorex. Apache-2.0.

//! Row `PF5314`: a round on a closed tangent ring whose link's rail rolls over a smooth seam of
//! its wall onto the next link's wall before their joint (SolidCraft T-4812's sliver rim,
//! reduced). Under `Proofs::Sample` the links are traced by the pin's sampled trace, and the
//! two links meet at the crossing that trace reads, as the pin's Join meets them in the rolled
//! rail's ball (`join::rolled_sides`). The ring here is the rim of a drum's tilted cap, its wall
//! split smoothly at half height.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::{ChainAngles, pick_at, tangent_edge_chain};
use scx_boolean::{BooleanOp, Tool, boolean_with, split_faces};
use scx_brep::op::{Cx, MergeFaces, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, Entity, EntityKind, Face};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

/// Every full-turn cylinder face replaced by its NURBS image over one turn.
fn nurbs_walls(b: &Brep) -> Brep {
    let mut draft = b.clone().into_draft();
    for face in b.faces() {
        if let Surface::Cylinder(_) = face.surface() {
            let turn = face.surface().domain().u.period().unwrap();
            let bx = face.uv_box().unwrap();
            let over = Extent2d::from_bounds(bx.min().x, bx.min().y, bx.min().x + turn, bx.max().y)
                .unwrap();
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

/// A drum of radius 30 and height 20 on the xy plane, its wall split at `z = 10` into two
/// faces meeting smoothly (NURBS images of the cylinder where `nurbs`), its top cut off by the
/// plane `z = 10 + slope x`: the cut's rim is one ellipse, a closed tangent ring of three
/// links, its arc above the wall's seam and the arc below it, split by the wall's own cut at
/// `x = -30`.
fn capped_drum(slope: f64, nurbs: bool) -> Brep {
    let axis = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(-1.0, 0.0, 0.0)).unwrap();
    let drum = made::cylinder(&axis, mm(30.0), mm(20.0), &Document::default())
        .unwrap()
        .body;
    let walls: Vec<_> = drum
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(Face::id)
        .collect();
    let seam = Surface::Plane(Plane::new(
        Frame::new(Point3::new(0.0, 0.0, 10.0), Vec3::Z, Vec3::X).unwrap(),
    ));
    let split = under(Proofs::Prove, |cx| {
        split_faces(&drum, &walls, &[Tool::Surface(&seam)], cx)
    })
    .unwrap()
    .body;
    let n = Vec3::new(-slope, 0.0, 1.0).normalized().unwrap().as_vec();
    let along = Vec3::Y.cross(n).normalized().unwrap().as_vec();
    let o = Point3::new(0.0, 0.0, 10.0) - along * 50.0 - Vec3::Y * 50.0;
    let knife = made::block(
        &Frame::new(o, n, along).unwrap(),
        [100.0, 100.0, 40.0].map(mm),
        &Document::default(),
    )
    .unwrap()
    .body;
    let cut = under(Proofs::Prove, |cx| {
        boolean_with(
            &split,
            &knife,
            BooleanOp::Subtract,
            MergeFaces::KeepOperandEdges,
            cx,
        )
    })
    .unwrap()
    .body;
    if nurbs { nurbs_walls(&cut) } else { cut }
}

/// The cut's rim: the tangent chain through its points over `x = 20` and `x = -20`.
fn rim(body: &Brep, slope: f64) -> Vec<EdgeId> {
    let r = 30.0f64;
    let at = |x: f64, y: f64| Point3::new(x, y, 10.0 + slope * x);
    let y20 = (r * r - 400.0).sqrt();
    let found = pick_at(
        body,
        &[at(20.0, y20), at(-20.0, -y20)],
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

fn rounded(body: &Brep, slope: f64, r: f64, proofs: Proofs) -> Result<Brep, String> {
    let ask = BlendAsk {
        edges: rim(body, slope),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    under(proofs, |cx| blend(body, &[ask], cx))
        .map(|b| b.done.body)
        .map_err(|e| format!("{e:?}"))
}

/// A drum's capped rim rounded under `Proofs::Sample`: the upper arc's rail on the upper wall
/// rolls over the wall's smooth seam onto the lower wall before each of its joints, and the
/// links meet at the crossing their sampled trace read (row PF5314, `rolled_exit`). The body
/// is a solid with nothing found, and its volume is the analytic drum's (truth: the same
/// round on the cylinder walls under Prove) to within the zone times the round's area, under the
/// rim's length (at most the ellipse's major circle, `2 pi 30 sqrt(1 + s^2)`) times a half turn of
/// the ball (`pi r`). That is a coarse comparison, no proved bound: the round's rail across the
/// wall's seam is traced by samples, and its net's distance from the exact surface is an estimate
/// at them, not a bound over the whole surface. Prove's are held closer, to what they were
/// measured at.
///
/// The reduced ring does not reproduce the design's refusal: on the NURBS image of a cylinder
/// the certified leave reads the seam's crossing too, and main built it; on T-4812's spline
/// walls it reads none. It pins the sampled arm's answer to the truth. The Full check's SSI of
/// the upper wall and the round, tangent along the seam, is left undecided under both modes
/// (`SsiRefused { Unresolved }`, a few `1e-6` wide), so `undecided` is not asserted.
#[test]
fn a_capped_drums_rim_round_meets_across_the_walls_seam_under_sample() {
    for (slope, r) in [(0.2, 1.0), (0.2, 1.5), (0.3, 1.0)] {
        let truth = vol(&rounded(&capped_drum(slope, false), slope, r, Proofs::Prove).unwrap());
        let body = capped_drum(slope, true);
        assert!(
            body.faces()
                .any(|f| matches!(f.surface(), Surface::Nurbs(_))),
            "slope {slope}: NURBS walls"
        );
        assert_eq!(rim(&body, slope).len(), 3, "slope {slope}: three links");
        let zone = body.resolution().zone().mm();
        let length = 2.0 * PI * 30.0 * (1.0 + slope * slope).sqrt();
        let reach = zone * length * PI * r;
        // under Prove a close ceiling, over the 6.4e-5 measured at most: a regression's, no bound
        for (proofs, reach) in [(Proofs::Sample, reach), (Proofs::Prove, 7e-5)] {
            let out = rounded(&body, slope, r, proofs)
                .unwrap_or_else(|e| panic!("slope {slope} r {r} {proofs:?}: {e}"));
            let found = under(Proofs::Prove, |cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
            assert_eq!(found.class, Class::Solid, "slope {slope} r {r} {proofs:?}");
            assert!(
                found.list.is_empty(),
                "slope {slope} r {r} {proofs:?}: {:?}",
                found.list
            );
            // a round for each wall: the lower wall's own cut parts its round no more (row PF12844)
            assert_eq!(
                out.faces().count(),
                body.faces().count() + 2,
                "slope {slope} r {r} {proofs:?}: faces"
            );
            let v = vol(&out);
            assert!(
                (v - truth).abs() <= reach,
                "slope {slope} r {r} {proofs:?}: volume {v}, truth {truth}, reach {reach:e}"
            );
        }
    }
}
