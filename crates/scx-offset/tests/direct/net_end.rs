// Written for solidcorex. Apache-2.0.
//! A round held as a net, with a second blend on its end arc, beside a face that moves while no net
//! may be read as the cylinder it is: the round and the blend stay put, run on along their own
//! surfaces, and the moved face cuts them.
use super::*;
use scx_blend::Chamfer;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{NoTrace, Proofs, Settings};

/// The plane face of `b` square to `n` within 0.01 through `at`.
fn plane_at(b: &Brep, n: Vec3, at: Point3) -> FaceId {
    b.faces()
        .find(|f| {
            let Surface::Plane(p) = f.surface() else {
                return false;
            };
            let z = p.frame().z().as_vec();
            z.dot(n).abs() > 0.99 && (at - p.frame().origin()).dot(z).abs() < 1e-7
        })
        .unwrap()
        .id()
}

/// Block 20 with a corner cut out: the faces whose edge is rounded, and the one the round ends on.
struct Blank {
    body: Brep,
    faces: [FaceId; 3],
}

/// An outside round on the edge y = 12, z = 0 from x = 12 to 20 (`step` false), or a fillet along
/// y = 8, z = 8 from x = 2 to 20.
fn blank(step: bool, cx: &mut Cx<'_>) -> Blank {
    let base = scx_make::block(&Frame::WORLD, [mm(20.); 3], cx)
        .unwrap()
        .body;
    let mut cut = |b: &Brep, at: Frame, size: [f64; 3]| {
        let tool = scx_make::block(&at, size.map(mm), cx).unwrap().body;
        boolean(b, &tool, BooleanOp::Subtract, cx).unwrap().body
    };
    let (body, at) = if step {
        let b = cut(&base, frame(-5., 8., 8.), [35.; 3]);
        let b = cut(&b, frame(-28., -5., -5.), [30., 40., 60.]);
        (b, Point3::new(2., 8., 8.))
    } else {
        let b = cut(&base, frame(12., 12., -2.), [25.; 3]);
        (b, Point3::new(12., 12., 0.))
    };
    let faces = [Vec3::Z, Vec3::Y, Vec3::X].map(|n| plane_at(&body, n, at));
    Blank { body, faces }
}

fn edge_between(b: &Brep, f: FaceId, g: FaceId) -> EdgeId {
    let on = |e: &scx_brep::Edge<'_>, f| e.fins().any(|n| n.face == f);
    b.edges().find(|e| on(e, f) && on(e, g)).unwrap().id()
}

/// `b` with the edge between two of its faces blended, `ids` carried, and the new face.
fn blended(
    b: &Brep,
    (f, g): (FaceId, FaceId),
    (size, section): (Size, Section),
    ids: &mut [FaceId],
    cx: &mut Cx<'_>,
) -> (Brep, FaceId) {
    let edges = vec![edge_between(b, f, g)];
    let made = scx_blend::blend(
        b,
        &[BlendAsk {
            edges,
            size,
            section,
        }],
        cx,
    )
    .unwrap();
    for id in ids {
        *id = *made.done.changes.faces.kept(*id).first().unwrap();
    }
    (made.done.body, made.made.first().unwrap().face())
}

const fn chamfer(d: f64) -> (Size, Section) {
    (
        Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        Section::Chord,
    )
}
const fn round(r: f64) -> (Size, Section) {
    (Size::Radius(Length::from_mm(r)), Section::Circle)
}

/// Every curved face of `b` as a net.
fn as_nets(b: &Brep, doc: Document) -> Brep {
    let mut draft = b.edit();
    for f in b.faces().filter(|f| {
        matches!(
            f.surface(),
            Surface::Cylinder(_) | Surface::Cone(_) | Surface::Torus(_)
        )
    }) {
        let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
        draft.face_mut(f.id()).unwrap().surface =
            Surface::Nurbs(std::sync::Arc::new(net).with_smooth_periods());
        draft
            .write_pcurves_fitting(
                f.id(),
                &doc,
                Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
    }
    draft.finish(&doc).unwrap().0
}

fn turn(point: Point3, axis: Vec3, angle: f64) -> Motion {
    let axis = axis.normalized().unwrap();
    Motion::Rotate { point, axis, angle }
}

/// The corner block with its round, `second` on the round's end and, where `far` is not 0, a chamfer
/// of that size between the wall and the far end, put on before the round or after it. The curved
/// faces are nets. Gives the floor, the wall and the far chamfer.
fn dressed(
    step: bool,
    second: (Size, Section),
    (far, first): (f64, bool),
    cx: &mut Cx<'_>,
) -> (Brep, [FaceId; 2], Vec<FaceId>) {
    let b = blank(step, cx);
    let end = plane_at(&b.body, Vec3::X, Point3::new(20., 5., 5.));
    let mut ids = [b.faces[0], b.faces[1], b.faces[2], end, end];
    let mut body = b.body;
    let bevel = |body: &mut Brep, ids: &mut [FaceId; 5], cx: &mut Cx<'_>| {
        let (made, face) = blended(body, (ids[1], ids[3]), chamfer(far), ids, cx);
        *body = made;
        ids[4] = face;
    };
    if far > 0. && first {
        bevel(&mut body, &mut ids, cx);
    }
    let (body, one) = blended(&body, (ids[0], ids[1]), round(1.), &mut ids, cx);
    let (mut body, _) = blended(&body, (one, ids[2]), second, &mut ids, cx);
    if far > 0. && !first {
        bevel(&mut body, &mut ids, cx);
    }
    let named = if far > 0. { vec![ids[4]] } else { Vec::new() };
    (as_nets(&body, *cx.doc), [ids[0], ids[1]], named)
}

fn in_both_modes(test: impl Fn(&str, &mut Cx<'_>)) {
    let doc = Document::default();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let settings = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(true);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        test(&format!("{proofs:?}"), cx);
    }
}

/// The volumes are integrals over sections square to x, made apart from the kernel. With t the
/// distance from the round's end, a section is the corner of the moved floor and wall less what the
/// round takes, joined to the disc about the round's axis that the second blend fills: its radius
/// is 1 + d - t for a chamfer d, and 1 + d - sqrt(d^2 - (t - d)^2) for a ball d. On the step air
/// and material change places. Tilts are turned about the edge the round took off.
#[test]
fn a_moved_face_cuts_a_net_round_and_the_blend_on_its_end() {
    let push = |d: f64| Motion::Offset(mm(d));
    let corner = Point3::new(12., 12., 0.);
    in_both_modes(|mode, cx| {
        for (step, second, pick, by, volume) in [
            (false, chamfer(0.3), 1, push(-0.125), 6_699.074_558_758),
            (false, round(0.5), 0, push(-0.125), 6_677.035_455_089),
            (
                false,
                chamfer(0.66),
                1,
                turn(corner, Vec3::X, 0.02),
                6_686.776_425_949,
            ),
            (true, chamfer(0.3), 0, push(0.5), 4_715.938_908_209),
        ] {
            let what = format!("{mode} step {step} {second:?} {pick} {by:?}");
            let (b, faces, _) = dressed(step, second, (0., false), cx);
            let made = direct::move_faces(&b, &[faces[pick]], by, cx)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let got = valid(&made.body, cx);
            assert!((got - volume).abs() < 1e-7, "{what}: {got} for {volume}");
        }
    });
}

/// The ball blend leaves the round square to its end, so a wall tilted inside the round's own top
/// line no longer meets it there: nothing closes the blend, and the move is refused. The order the
/// far chamfer was made in turns the blend's edge on the wall round; with the chamfer first the
/// move once closed the blend on the far crossing of the end face and the wall, 0.38 up for 1.61.
/// The corner stays at its own crossing, 1.66 up (row PF12122), which no one curve joins to the
/// blend's other end.
#[test]
fn a_ball_blend_a_tilted_wall_leaves_open_is_refused_whichever_way_its_edge_runs() {
    in_both_modes(|mode, cx| {
        for far in [(0., false), (0.4, false), (0.4, true)] {
            let (b, [_, wall], named) = dressed(false, round(0.17), far, cx);
            let tilt = turn(Point3::new(12., 12., 0.), Vec3::X, 0.02);
            let made = direct::prepare_with_chamfers(&b, &[wall], &named, cx)
                .and_then(|p| p.apply(tilt, cx))
                .map(|made| made.body.faces().len());
            assert!(
                matches!(
                    &made,
                    Err(scx_offset::OffsetError::Local(
                        scx_local::LocalError::Refused(scx_local::LocalRefusal::Replace(
                            scx_local::ReplaceRefusal::GapDoesNotClose {
                                cause: scx_local::GapCause::NoCurve { .. },
                                ..
                            }
                        ))
                    ))
                ),
                "{mode} {far:?}: {made:?}"
            );
        }
    });
}
