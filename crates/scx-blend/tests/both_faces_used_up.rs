// Written for solidcorex. Apache-2.0.
//! Row `PF9125`: a blend as wide as both faces beside its edge at once (a chamfer or a round of 10 on
//! a part 10 high and 10 wide). On NURBS faces that are planes it takes both whole, as on the
//! planes themselves, wherever the part stands.
#![allow(clippy::unwrap_used, reason = "a failed fixture fails the test")]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::relations::{Map, moved};

use crate::sc::{edges_at, extrude_in, extrude_xy, frame, mm, polygon, sound, vol};

/// The part as drawn, and moved and turned as rounding refused it most.
fn placements() -> Vec<Map> {
    let by = |x: f64, y: f64, z: f64| Affine::translation(Vec3::new(x, y, z));
    let turn = |axis: Vec3, angle: f64| Affine::rotation(Point3::ORIGIN, axis, angle).unwrap();
    [
        ("drawn", by(0.0, 0.0, 0.0)),
        ("up 4090.1", by(0.0, 0.0, 4090.1)),
        ("all ways", by(-1023.7, 511.3, 77.7)),
        (
            "turned 1 radian, 100 out",
            by(100.0, -30.0, 0.0) * turn(Vec3::new(0.0, 0.0, 1.0), 1.0),
        ),
        (
            "turned about (1, 2, 3)",
            turn(Vec3::new(1.0, 2.0, 3.0), 0.7),
        ),
    ]
    .map(|(name, affine)| Map {
        name,
        affine,
        scale: 1.0,
    })
    .to_vec()
}

fn on_nets(b: &Brep) -> Brep {
    scx_bodyq::nurbs_twin(b, &[]).unwrap().body
}

/// The edge at `at`, 10 long between faces `turn` radians apart inside the part, blended at a setback
/// of 10 and a hair less or more (within the resolution, where nothing is left of the faces either): the
/// section taken, all along the edge, and `left` faces.
fn takes_whole(what: &str, part: &Brep, at: [f64; 3], turn: f64, left: usize) {
    let e: Vec<EdgeId> = edges_at(part, &[at]);
    let nets = on_nets(part);
    let mut wrong = Vec::new();
    for m in placements() {
        let after = on_nets(&moved(part, &m).unwrap());
        for (body, made) in [(moved(&nets, &m).unwrap(), "before"), (after, "after")] {
            let before = vol(&body);
            for setback in [9.999_99, 10.0, 10.0 + 1e-6] {
                let r = setback * fmath::tan(turn / 2.0);
                let chamfer = setback * setback * fmath::sin(turn) / 2.0;
                // the kite between the edge, the feet and the ball's centre, less the ball's sector
                let round = setback * r - r * r * (PI - turn) / 2.0;
                for (size, section, taken) in [
                    (
                        Size::Chamfer(Chamfer::Equal(mm(setback))),
                        Section::Chord,
                        chamfer,
                    ),
                    (Size::Radius(mm(r)), Section::Circle, round),
                ] {
                    for proofs in [Proofs::Sample, Proofs::Prove] {
                        let case = format!(
                            "{what}, {}, nets {made} the move, {section:?} {setback}, {proofs:?}",
                            m.name
                        );
                        let ask = BlendAsk {
                            edges: e.clone(),
                            size: size.clone(),
                            section,
                        };
                        let doc = Document::default();
                        let settings = Settings::new().with_proofs(proofs);
                        let (mut scratch, stop) = (Scratch::new(), Stop::new());
                        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                        let b = match blend_with(&body, &[ask], &BlendOptions::default(), &mut cx) {
                            Ok(b) => b.done.body,
                            Err(x) => {
                                wrong.push(format!("{case}: {x:?}"));
                                continue;
                            }
                        };
                        sound(&case, &b);
                        let off = before - vol(&b) - 10.0 * taken;
                        if off.abs() > 1e-6 || b.faces().count() != left {
                            wrong.push(format!("{case}: {off:e} off, {} faces", b.faces().count()));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

#[test]
fn a_blend_as_wide_as_both_faces_of_a_nurbs_box_takes_them_whole() {
    let sq = polygon(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]);
    let b = extrude_xy(sq, vec![], 0.0, 10.0);
    takes_whole("box", &b, [0.0, 5.0, 10.0], PI / 2.0, 5);
}

/// The side wall turns out by 0.1 over 5 past the edge's far end, and the top runs on beside it.
#[test]
fn a_blend_as_wide_as_both_faces_of_a_nurbs_prism_ends_on_its_section() {
    let p = polygon(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 15.0],
        [-0.1, 15.0],
        [0.0, 10.0],
    ]);
    let b = extrude_xy(p, vec![], 0.0, 10.0);
    takes_whole("prism", &b, [0.0, 5.0, 10.0], PI / 2.0, 8);
}

/// Faces 70 degrees apart, a rhombus of side 10: no corner of it stands on a round number.
#[test]
fn a_blend_as_wide_as_both_faces_of_a_nurbs_rhombus_takes_them_whole() {
    let turn = 70_f64.to_radians();
    let [x, y] = [10.0 * fmath::cos(turn), 10.0 * fmath::sin(turn)];
    let f = frame([0.0; 3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let p = polygon(&[[0.0, 0.0], [10.0, 0.0], [10.0 + x, y], [x, y]]);
    let b = extrude_in(&f, p, vec![], 0.0, 10.0);
    takes_whole("rhombus", &b, [0.0, 5.0, 0.0], turn, 5);
}
