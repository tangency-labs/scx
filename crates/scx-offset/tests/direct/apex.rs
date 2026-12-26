// Written for solidcorex. Apache-2.0.
//! The two rounds along a block's bottom edges deleted beside a chamfer on the exposed arc of
//! one: the chamfer's cone, run on, reaches its apex.
use super::*;
use scx_brep::op::{NoTrace, Settings};
use scx_num::cert::Proofs;

/// A block 20 x 22.5 x 20.5 with rounds `r` along two bottom edges that meet, the arc one of
/// them leaves on a side chamfered `h` along both faces; and the two rounds.
fn chamfered(r: f64, h: f64, cx: &mut Cx<'_>) -> (Brep, Vec<FaceId>) {
    let facing = |b: &Brep, n: Vec3| {
        b.faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(n) > 0.99)
            })
            .unwrap()
            .id()
    };
    let at = frame(-10., -11.25, -10.25);
    let b = scx_make::block(&at, [mm(20.), mm(22.5), mm(20.5)], cx)
        .unwrap()
        .body;
    let [low, left, front] = [-Vec3::Z, -Vec3::X, -Vec3::Y].map(|n| facing(&b, n));
    let edges = b
        .edges()
        .filter(|e| {
            let on = |id| e.fins().any(|f| f.face == id);
            on(low) && (on(left) || on(front))
        })
        .map(scx_brep::Edge::id)
        .collect();
    let round = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let b = scx_blend::blend(&b, &[round], cx).unwrap().done.body;
    let back = facing(&b, Vec3::Y);
    let arc = b
        .edges()
        .find(|e| {
            e.fins().any(|f| f.face == back)
                && e.fins()
                    .any(|f| matches!(b.face(f.face).unwrap().surface(), Surface::Cylinder(_)))
        })
        .unwrap()
        .id();
    let chamfer = BlendAsk {
        edges: vec![arc],
        size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(h))),
        section: Section::Chord,
    };
    let b = scx_blend::blend(&b, &[chamfer], cx).unwrap().done.body;
    let rounds = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    (b, rounds)
}

/// The rounds go whatever the body's turn and place, the chamfer's width, the order of the
/// picks and the proof mode, and at a quarter of the size. What is left missing is the chamfer's cone over the corner's
/// square: the integral over `[0, r]^2` of `max(hypot(x, y) - k, 0)`, `k = r - h` the cone's
/// radius on the side face.
#[test]
fn two_rounds_beside_a_chamfer_go_however_they_are_turned() {
    let doc = Document::default();
    let root2 = 2_f64.sqrt();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        for (r, h) in [(0.15, 0.075), (2., 0.5), (2., 1.5)] {
            let (b, rounds) = chamfered(r, h, cx);
            let k = r - h;
            let whole = r * r * r * (root2 + scx_num::fmath::ln(1. + root2)) / 3.;
            let gone = whole - r * r * k + std::f64::consts::PI * k * k * k / 12.;
            for (by, angle, x) in [(0.25, 0.41, 0.), (1., 0., 0.), (1., 0.7, 310.)] {
                let mut draft = b.edit();
                for m in [
                    Affine::uniform_scaling(Point3::ORIGIN, by),
                    Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), angle),
                    Ok(Affine::translation(Vec3::X * x)),
                ] {
                    draft.transform(&m.unwrap(), &doc).unwrap();
                }
                let placed = draft.finish(&doc).unwrap().0;
                let want = (20. * 22.5 * 20.5 - gone) * by * by * by;
                for picks in [[rounds[0], rounds[1]], [rounds[1], rounds[0]]] {
                    let at = format!("{proofs:?} r={r} h={h} by={by} angle={angle} x={x}");
                    let done = scx_local::delete_faces(&placed, &picks, cx)
                        .unwrap_or_else(|e| panic!("{at}: {e:?}"));
                    let got = valid(&done.body, cx);
                    assert!((got - want).abs() < 1e-9 * want, "{at}: {got} for {want}");
                    assert_eq!(done.body.faces().len(), 9, "{at}");
                }
            }
        }
    }
}
