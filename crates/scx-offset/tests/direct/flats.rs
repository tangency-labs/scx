// Written for solidcorex. Apache-2.0.
//! A tapered pocket with several flats on its wall: the flats deleted together, then the pocket
//! edited on. Each volume is a closed form.
use super::*;

const H: f64 = 17.;

/// A 40 by 40 by 30 block with its top at z = 10 and a pocket 17 deep in it, 11 across its
/// mouth's radius and 10 at the floor, flat at x = -10 (short of the floor's rim by `near`),
/// y = -9.6 and y = 9.5.
fn pocket(near: f64, cx: &mut Cx<'_>) -> Brep {
    use scx_boolean::{BooleanOp, boolean};
    let block = scx_make::block(&frame(-20., -20., -20.), [40., 40., 30.].map(mm), cx)
        .unwrap()
        .body;
    // the same taper run on past the block's top
    let taper = scx_make::cone(&frame(0., 0., -7.), [mm(10.), mm(11.2)], mm(1.2 * H), cx)
        .unwrap()
        .body;
    let clip = scx_make::block(
        &frame(-10. + near, -9.6, -30.),
        [30., 19.1, 60.].map(mm),
        cx,
    )
    .unwrap()
    .body;
    let tool = boolean(&taper, &clip, BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    boolean(&block, &tool, BooleanOp::Subtract, cx)
        .unwrap()
        .body
}

/// The block's volume less a taper `h` deep under the mouth of radius 11.
fn less(h: f64) -> f64 {
    let r = 11. - h / H;
    48_000. - core::f64::consts::PI * h * (121. + 11. * r + r * r) / 3.
}

fn holds(b: &Brep, want: f64, cx: &mut Cx<'_>) {
    let v = valid(b, cx);
    assert!((v - want).abs() < 1e-8 * want, "{v}, not {want}");
}

/// The plane face square to z at height `z`.
fn level(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z.abs() > 0.9999)
                && f.uses().all(|u| (u.start().point().z - z).abs() < 1e-6)
        })
        .unwrap()
        .id()
}

#[test]
fn a_tapered_pocket_whose_flats_are_deleted_together_still_moves_and_changes_depth() {
    let mut plain = PlainCx::new();
    let doc = Document::default();
    let cx = &mut plain.cx(&doc);
    for near in [-5e-6, 0., 5e-6, 1e-2] {
        let b = pocket(near, cx);
        let before = valid(&b, cx);
        let floor = level(&b, -7.);
        let flats: Vec<FaceId> = b
            .faces()
            .filter(|f| {
                matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z.abs() < 0.01)
                    && f.uses().all(|u| {
                        let p = u.start().point();
                        p.x.abs() < 15. && p.y.abs() < 15.
                    })
            })
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(flats.len(), 3);
        // The pocket moved whole: its faces come off the block and go in again.
        let mut whole = flats.clone();
        whole.push(floor);
        whole.extend(
            b.faces()
                .filter(|f| matches!(f.surface(), Surface::Cone(_)))
                .map(scx_brep::Face::id),
        );
        let by = Motion::Translate(Vec3::new(3., 1., 0.));
        let slid = direct::move_faces(&b, &whole, by, cx).unwrap().body;
        holds(&slid, before, cx);
        for picks in [flats.clone(), flats.iter().rev().copied().collect()] {
            let round = direct::delete_faces(&b, &picks, cx).unwrap().body;
            holds(&round, less(H), cx);
            let floor = level(&round, -7.);
            for d in [2., -2.] {
                let deep = direct::move_faces(&round, &[floor], Motion::Offset(mm(d)), cx)
                    .unwrap()
                    .body;
                holds(&deep, less(H - d), cx);
            }
            let wall = round
                .faces()
                .find(|f| matches!(f.surface(), Surface::Cone(_)))
                .unwrap()
                .id();
            let slid = direct::move_faces(&round, &[wall, floor], by, cx)
                .unwrap()
                .body;
            holds(&slid, less(H), cx);
        }
    }
}
