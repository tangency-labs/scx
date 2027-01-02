// Written for solidcorex. Apache-2.0.
//! Row `PF13486` (#4184, ruling D216): which strips have the shape of a chamfer.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{Chamfer, Size};
use scx_bodyq::{BodyqError, ChamferShapes, StripShape, Unclear, chamfer_shape};
use scx_boolean::{Tool, split_faces};
use scx_brep::{Brep, Document, Draft, EdgeId, EdgeShape, FaceId};
use scx_curve::{Curve, Line};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Corner, Region, Segment};
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_surface::{Plane, Surface};
use scx_taper::{Span, Taper};

use crate::sc_b11::{
    at, blended, block, chamfer, circle, cut, cylinder, edges_at, extrude_in, face_at, fillet,
    frame, mm, polygon, union, with_cx,
};

struct Shape {
    name: String,
    body: Brep,
    strip: [f64; 3],
}

fn shape(name: &str, body: Brep, strip: [f64; 3]) -> Shape {
    Shape {
        name: name.to_owned(),
        body,
        strip,
    }
}

/// A profile in y and z drawn along x from 0 to 40.
fn along_x(profile: &[[f64; 2]]) -> Brep {
    let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    extrude_in(&f, polygon(profile), Vec::new(), 0.0, 40.0)
}

fn tapered(degrees: f64, round: bool) -> Brep {
    let (x, y, h) = (45.0, 30.0, 25.0);
    let angle = degrees * (PI / 180.0);
    let b = with_cx(|cx| {
        let outline = polygon(&[[-x, -y], [x, -y], [x, y], [-x, y]]);
        let region = Region::new(outline, Vec::new(), cx.doc.resolution()).unwrap();
        scx_taper::extrude(
            &region,
            &at([0.0; 3]),
            Span::new(mm(0.0), mm(h)),
            Taper::new(-angle, Corner::Extend),
            cx,
        )
        .unwrap()
        .body
    });
    let b = if round {
        let out = fmath::tan(angle) * 0.5 * h;
        let ps: Vec<[f64; 3]> = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]]
            .iter()
            .map(|[p, q]| [p * (x + out), q * (y + out), 0.5 * h])
            .collect();
        fillet(&b, &ps, 8.0)
    } else {
        b
    };
    let feet = [
        [0.0, -30.0, 0.0],
        [0.0, 30.0, 0.0],
        [45.0, 0.0, 0.0],
        [-45.0, 0.0, 0.0],
    ];
    chamfer(&b, &feet, 1.5)
}

/// A box 40 x 30 x 20, its top edge at y 0 cut back by `dy` on the top and `dz` on the side.
fn bevelled(dy: f64, dz: f64) -> Brep {
    along_x(&[
        [dy, 20.0],
        [0.0, 20.0 - dz],
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 20.0],
    ])
}

fn shapes() -> Vec<Shape> {
    let mut all = Vec::new();
    let boxed = || block([0.0; 3], [40.0, 30.0, 20.0]);
    let edge = [20.0, 0.0, 20.0];
    let b15 = chamfer(&boxed(), &[edge], 1.5);
    all.push(shape("box 1.5", b15.clone(), [20.0, 0.75, 19.25]));
    all.push(shape(
        "box 1.5 drawn",
        bevelled(1.5, 1.5),
        [20.0, 0.75, 19.25],
    ));
    let b = boxed();
    let size = Size::Chamfer(Chamfer::Distances {
        first: mm(1.0),
        second: mm(2.0),
        along: face_at(&b, [20.0, 15.0, 20.0]),
    });
    let b = blended(&b, edges_at(&b, &[edge]), size, Section::Chord);
    all.push(shape("box 1x2", b, [20.0, 0.5, 19.0]));
    for (name, lean, round) in [
        ("foot upright", 0.0, false),
        ("foot upright R8", 0.0, true),
        ("foot 4 deg", 4.0, false),
        ("foot 4 deg R8", 4.0, true),
        ("foot -4 deg R8", -4.0, true),
    ] {
        let b = tapered(lean, round);
        let s = 0.75 * (1.0 - fmath::sin(lean * PI / 180.0));
        let c = 0.75 * fmath::cos(lean * PI / 180.0);
        let y = -30.0 + s;
        all.push(shape(name, b.clone(), [0.0, y, c]));
    }
    let rod = cylinder([0.0; 3], [0.0, 0.0, 1.0], 20.0, 30.0);
    let rod = chamfer(&rod, &[[20.0, 0.0, 30.0]], 1.5);
    all.push(shape("rod rim", rod, [0.0, 19.25, 29.25]));
    let cone = with_cx(|cx| {
        scx_make::cone(&at([0.0; 3]), [mm(20.0), mm(10.0)], mm(30.0), cx)
            .unwrap()
            .body
    });
    let cone = chamfer(&cone, &[[10.0, 0.0, 30.0]], 1.5);
    let (sin, cos) = (1.0 / 10f64.sqrt(), 3.0 / 10f64.sqrt());
    let mid = [0.0, 10.0 - 0.75 + 0.75 * sin, 30.0 - 0.75 * cos];
    all.push(shape("cone rim", cone, mid));
    let bored = cut(
        &boxed(),
        &cylinder([20.0, 15.0, -1.0], [0.0, 0.0, 1.0], 4.0, 30.0),
    );
    let bored = chamfer(&bored, &[[24.0, 15.0, 20.0]], 1.5);
    all.push(shape("bore rim", bored, [20.0, 19.75, 19.25]));
    let hole = cylinder([20.0, 0.0, -1.0], [0.0, 0.0, 1.0], 3.0, 30.0);
    all.push(shape("box 1.5, hole", cut(&b15, &hole), [5.0, 0.75, 19.25]));
    let small = cylinder([20.0, 0.75, -1.0], [0.0, 0.0, 1.0], 0.3, 30.0);
    all.push(shape(
        "box 1.5, hole inside",
        cut(&b15, &small),
        [5.0, 0.75, 19.25],
    ));
    let slot = block([18.0, -1.0, 15.0], [4.0, 40.0, 10.0]);
    let s = shape("box 1.5, slot", cut(&b15, &slot), [5.0, 0.75, 19.25]);
    all.push(s);
    for (name, at) in [
        ("box 1.5, slot along", 5.0),
        ("slot along at 4", 4.0),
        ("slot along at 2.8", 2.8),
    ] {
        let slot = block([-1.0, at, 15.0], [50.0, 4.0, 10.0]);
        all.push(shape(name, cut(&b15, &slot), [5.0, 0.75, 19.25]));
    }
    // the top and the side drawn as narrow pieces
    let split = along_x(&[
        [1.5, 20.0],
        [0.0, 18.5],
        [0.0, 17.5],
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 20.0],
        [3.5, 20.0],
        [2.5, 20.0],
    ]);
    let s = shape("box 1.5, split", split, [20.0, 0.75, 19.25]);
    all.push(s);
    let two = [
        [3.0, 20.0],
        [1.0, 19.0],
        [0.0, 17.0],
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 20.0],
    ];
    let two = along_x(&two);
    all.push(shape("two alike, upper", two.clone(), [20.0, 2.0, 19.5]));
    all.push(shape("two alike, lower", two, [20.0, 0.5, 18.0]));
    let uneven = [
        [4.0, 20.0],
        [3.5, 19.7],
        [0.0, 15.0],
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 20.0],
    ];
    let uneven = along_x(&uneven);
    all.push(shape(
        "small beside wide, small",
        uneven.clone(),
        [20.0, 3.75, 19.85],
    ));
    all.push(shape(
        "small beside wide, wide",
        uneven,
        [20.0, 1.75, 17.35],
    ));
    for d in [3.0, 5.0, 5.3, 6.0, 6.66, 6.68, 8.0, 10.0, 10.1, 15.0] {
        let name = format!("slope {d} x {d}");
        all.push(shape(
            &name,
            bevelled(d, d),
            [20.0, 0.5 * d, 20.0 - 0.5 * d],
        ));
    }
    // a plate 3 thick: its upper edge cut alone, the lower one cut too, the lower one rounded
    for d in [0.3, 0.8, 1.0, 1.01] {
        let strip = [20.0, 0.5 * d, 3.0 - 0.5 * d];
        let one = [
            [d, 3.0],
            [0.0, 3.0 - d],
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, 3.0],
        ];
        let one = along_x(&one);
        all.push(shape(&format!("plate 3, {d} once"), one.clone(), strip));
        let round = fillet(&one, &[[20.0, 0.0, 0.0]], 0.8);
        all.push(shape(&format!("plate 3, {d} over a round"), round, strip));
        // a round that leaves less of the edge than it takes
        let round = fillet(&one, &[[20.0, 0.0, 0.0]], 1.4);
        all.push(shape(
            &format!("plate 3, {d} over a big round"),
            round,
            strip,
        ));
        let smooth = Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::EqualArea,
        };
        let low_edge = edges_at(&one, &[[20.0, 0.0, 0.0]]);
        let round = blended(&one, low_edge, Size::Radius(mm(0.8)), smooth);
        all.push(shape(
            &format!("plate 3, {d} over a smooth round"),
            round,
            strip,
        ));
        let low = [
            [d, 3.0],
            [0.0, 3.0 - d],
            [0.0, 1.0],
            [1.0, 0.0],
            [30.0, 0.0],
            [30.0, 3.0],
        ];
        all.push(shape(
            &format!("plate 3, {d} over a cut"),
            along_x(&low),
            strip,
        ));
    }
    // an inside corner filled by a strip
    let inside = along_x(&[
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 5.0],
        [11.5, 5.0],
        [10.0, 6.5],
        [10.0, 20.0],
        [0.0, 20.0],
    ]);
    all.push(shape("inside corner 1.5", inside, [20.0, 10.75, 5.75]));
    // its flat side ends at two edges that run to the cone's tip
    let half = with_cx(|cx| scx_make::cone(&at([0.0; 3]), [mm(20.0), mm(0.0)], mm(30.0), cx));
    let half = cut(
        &half.unwrap().body,
        &block([-30.0, -30.0, -1.0], [60.0, 30.0, 50.0]),
    );
    let half = chamfer(&half, &[[0.0; 3]], 1.5);
    all.push(shape("half a cone 1.5", half, [0.0, 0.75, 0.75]));
    all
}

fn read(b: &Brep, f: FaceId) -> StripShape {
    chamfer_shape(b, f, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// In short: the setbacks, the smaller first, or why not.
fn short(got: &StripShape) -> String {
    match got {
        StripShape::Chamfer(c) => {
            let mut d = c.sides.each_ref().map(|s| s.setback.mm());
            d.sort_by(f64::total_cmp);
            format!("{:.4} {:.4}", d[0], d[1])
        }
        StripShape::Unclear {
            why: Unclear::Pairs,
            ..
        } => "pairs".to_owned(),
        StripShape::Unclear {
            why: Unclear::SideBySide(_),
            ..
        } => "side by side".to_owned(),
        StripShape::Unclear {
            why: Unclear::Wide(_),
            ..
        } => "wide".to_owned(),
        StripShape::Unclear {
            why: Unclear::Uncertain,
            ..
        } => "uncertain".to_owned(),
        StripShape::Other => "other".to_owned(),
    }
}

fn put(b: &Brep, a: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(a, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

const EQUAL: &str = "1.5000 1.5000";

/// The answer for every shape, worked out by hand from the sizes drawn: a chamfer where each setback is at
/// most a third of its face, counted between the virtual edges, unclear up to a half.
fn expected(name: &str) -> String {
    let equal = |d: &str| {
        let d: f64 = d.parse().unwrap();
        format!("{d:.4} {d:.4}")
    };
    if let Some(d) = name.strip_prefix("slope ") {
        // of the side, 20 high
        let d = d.split(' ').next().unwrap();
        return match d {
            "3" | "5" | "5.3" | "6" | "6.66" => equal(d),
            "6.68" | "8" | "10" => "wide".to_owned(),
            _ => "other".to_owned(),
        };
    }
    if let Some(d) = name.strip_prefix("plate 3, ") {
        // of the edge, 3 high, whatever is cut off its other end
        let d = d.split(' ').next().unwrap();
        return match d {
            "1.01" | "1.4" => "wide".to_owned(),
            _ => equal(d),
        };
    }
    match name {
        "box 1x2" => "1.0000 2.0000".to_owned(),
        // the top reaches from the virtual edge to the slot: 5, 4 and 2.8 wide
        "slot along at 4" => "wide".to_owned(),
        "slot along at 2.8" => "other".to_owned(),
        n if n.starts_with("two alike") || n.starts_with("small beside wide") => {
            "side by side".to_owned()
        }
        _ => EQUAL.to_owned(),
    }
}

/// Every shape as it was made, as splines, and as splines turned and 12,000 from the origin: one answer.
#[test]
fn a_chamfer_is_known_by_its_shape() {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.83).unwrap();
    let away = Affine::translation(Vec3::new(7000.0, -3000.0, 9000.0));
    let mut wrong = Vec::new();
    for s in shapes() {
        let p = s.strip;
        let net = scx_bodyq::nurbs_twin(&s.body, &[]).unwrap().body;
        let far = put(&put(&net, &turn), &away);
        let q = away.apply(turn.apply(Point3::new(p[0], p[1], p[2])));
        for (how, b, p) in [
            ("exact", &s.body, p),
            ("spline", &net, p),
            ("far spline", &far, [q.x, q.y, q.z]),
        ] {
            let (got, want) = (short(&read(b, face_at(b, p))), expected(&s.name));
            if got != want {
                wrong.push(format!("{}, {how}: {got}, not {want}", s.name));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Every shape mirrored, exact and as splines: the surfaces look the other way, the answers stay.
#[test]
fn a_mirrored_part_says_the_same() {
    let mirror = Affine::reflection(Point3::new(3.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let mut reversed = 0;
    for s in shapes() {
        let net = scx_bodyq::nurbs_twin(&s.body, &[]).unwrap().body;
        for (how, b) in [("exact", &s.body), ("spline", &net)] {
            let b = put(b, &mirror);
            reversed += b
                .faces()
                .filter(|f| match f.surface() {
                    Surface::Cylinder(c) => c.sense() == Sense::Reversed,
                    Surface::Cone(c) => c.sense() == Sense::Reversed,
                    _ => false,
                })
                .count();
            let [x, y, z] = s.strip;
            let got = short(&read(&b, face_at(&b, [6.0 - x, y, z])));
            assert_eq!(got, expected(&s.name), "{}, {how}", s.name);
        }
    }
    assert!(reversed > 0);
}

/// One plane strip along an edge 40 long whose top is flat to x 20 and from there on slopes up by 1 in 10
/// from the strip's own edge: it runs between the side and either top, by 1.5 and 1.5 or by 1.5 and
/// 1.35, and nothing says which pair is meant.
#[test]
fn a_strip_beside_two_tops_is_unclear() {
    let run = |x: [f64; 2], back: f64| {
        let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let at = [
            [1.5, 20.0],
            [0.0, 18.5],
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, back],
        ];
        extrude_in(&f, polygon(&at), Vec::new(), x[0], x[1])
    };
    let (flat, sloped) = (run([0.0, 20.0], 20.0), run([20.0, 40.0], 22.85));
    for b in [union(&flat, &sloped), union(&sloped, &flat)] {
        for b in [scx_bodyq::nurbs_twin(&b, &[]).unwrap().body, b] {
            let tops = [[10.0, 15.0, 20.0], [30.0, 15.0, 21.35]].map(|p| face_at(&b, p));
            let side = face_at(&b, [5.0, 0.0, 9.0]);
            for x in [10.0, 30.0] {
                let got = read(&b, face_at(&b, [x, 0.75, 19.25]));
                let StripShape::Unclear {
                    why: Unclear::Pairs,
                    between: pairs,
                } = &got
                else {
                    panic!("{x}: {got:?}");
                };
                assert_eq!(pairs.len(), 2, "{pairs:?}");
                for top in tops {
                    let has = |p: &[Vec<FaceId>; 2]| {
                        p.iter().any(|f| f.contains(&top)) && p.iter().any(|f| f.contains(&side))
                    };
                    assert!(pairs.iter().any(has), "{top:?}, {side:?}: {pairs:?}");
                }
            }
        }
    }
}

/// All round the foot of a box with rounded uprights, its walls upright or leaning: each piece of the
/// chamfer is known, the ones round the uprights too, and nothing else of the box is. Round a leaning upright, a cylinder
/// aslant to the bottom, it is read and not proved, and so are the straight pieces: the bottom's width ends at those.
#[test]
fn every_piece_of_a_chain_is_known() {
    for lean in [0.0, 4.0, -4.0] {
        let b = tapered(lean, true);
        for b in [scx_bodyq::nurbs_twin(&b, &[]).unwrap().body, b] {
            let mut by_places = 0;
            for f in b.faces() {
                let low = f.uses().all(|u| u.edge().start().point().z < 2.0);
                let flat = f.uses().all(|u| u.edge().start().point().z.abs() < 1e-6);
                let got = read(&b, f.id());
                by_places += usize::from(sampled(&got) == Some(true));
                let got = short(&got);
                if low && !flat {
                    let d: Vec<f64> = got.split(' ').filter_map(|x| x.parse().ok()).collect();
                    let near = d.len() == 2 && d.iter().all(|d| (d - 1.5).abs() < 1e-3);
                    assert!(near, "{lean}, {:?}: {got}", f.id());
                } else {
                    assert_eq!(got, "other", "{lean}, {:?}", f.id());
                }
            }
            assert_eq!(by_places > 0, lean != 0.0, "{lean}: {by_places}");
        }
    }
}

/// The box cut by a wedge that runs across at a slant, so that the strip is 1.5 wide on the top in the
/// middle and `1.5 - 20 e` and `1.5 + 20 e` at its ends.
fn slanted(e: f64) -> Brep {
    let run = [1.0, e, 0.0];
    let f = frame([20.0, 0.0, 0.0], run, [-e, 1.0, 0.0]);
    let wedge = polygon(&[[1.5, 20.0], [6.5, 25.0], [-5.0, 25.0], [-5.0, 13.5]]);
    let wedge = extrude_in(&f, wedge, Vec::new(), -50.0, 50.0);
    cut(&block([0.0; 3], [40.0, 30.0, 20.0]), &wedge)
}

/// One part in a thousand of the setback along the run is no difference, more is.
#[test]
fn a_strip_that_widens_is_no_chamfer() {
    for (widens, known) in [
        (0.0, true),
        (0.0014, true),
        (0.0017, false),
        (0.1, false),
        (1.0, false),
    ] {
        let e = widens / 40.0;
        let b = slanted(e);
        let off = 0.75 / (1.0 + e * e).sqrt();
        let got = read(&b, face_at(&b, [20.0 - e * off, off, 19.25]));
        assert_eq!(
            matches!(got, StripShape::Chamfer(_)),
            known,
            "{widens}: {got:?}"
        );
    }
}

/// The seam of a rod and of a bore lies where the rod was begun. The answer doesn't hang on it, and the
/// widths hardly do: they are read at places that start there.
#[test]
fn a_seam_in_another_place_changes_nothing() {
    for bore in [false, true] {
        let mut widths: Vec<[f64; 2]> = Vec::new();
        for turn in [0.0, 0.3, 0.6131, 0.9, 1.226, PI / 2.0, 1.9, PI] {
            let x = [fmath::cos(turn), fmath::sin(turn), 0.0];
            let z = if bore { -1.0 } else { 0.0 };
            let f = frame([20.0, 15.0, z], [0.0, 0.0, 1.0], x);
            let (r, h) = if bore { (4.0, 30.0) } else { (20.0, 20.0) };
            let round = with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx).unwrap().body);
            let b = if bore {
                cut(&block([0.0; 3], [40.0, 30.0, 20.0]), &round)
            } else {
                round
            };
            let (c, s) = (fmath::cos(turn + 1.0), fmath::sin(turn + 1.0));
            let b = chamfer(&b, &[[20.0 + r * c, 15.0 + r * s, 20.0]], 1.5);
            let m = if bore { r + 0.75 } else { r - 0.75 };
            let f = face_at(&b, [20.0 + m * c, 15.0 + m * s, 19.25]);
            let StripShape::Chamfer(c) = read(&b, f) else {
                panic!("{bore}, {turn}: {:?}", read(&b, f));
            };
            assert!(
                c.sides.iter().all(|s| (s.setback.mm() - 1.5).abs() < 1e-9),
                "{c:?}"
            );
            let mut w = c.sides.map(|s| s.width.mm());
            w.sort_by(f64::total_cmp);
            widths.push(w);
        }
        // From the bore, `a` from x, the top is 20 / cos a - 4 wide to its end at x and 15 / sin a - 4
        // to its side: below 16.0368 on half of the turn. Across the rod it is 40.
        let want = if bore { [16.0368, 20.0] } else { [20.0, 40.0] };
        for w in &widths {
            for k in [0, 1] {
                let off = (w[k] - want[k]).abs();
                assert!(off < 0.02 * want[k], "{bore}: {widths:?}");
            }
        }
    }
}

/// A plate 400 long with `n` holes beside its bevelled edge.
fn holed(n: usize) -> Brep {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let holes = (0..n)
        .map(|k| circle([(k as f64 + 0.5) * 400.0 / n as f64, 10.0], 1.0))
        .collect();
    let b = extrude_in(
        &f,
        polygon(&[[0.0, 0.0], [400.0, 0.0], [400.0, 30.0], [0.0, 30.0]]),
        holes,
        0.0,
        20.0,
    );
    chamfer(&b, &[[200.0, 0.0, 20.0]], 1.5)
}

/// The work grows with the edges beside the strip, and with the square of the number of faces behind a
/// face beside it: four times the holes take less than the sixteen times of that square. A grant of just what it takes is enough, one less is
/// not, and a stop comes out as a stop.
#[test]
fn the_look_is_paid_for_and_can_be_stopped() {
    let look = |b: &Brep, grant: u64, stop: &Stop| {
        let mut budget = Budget::new(grant);
        let f = face_at(b, [200.0, 0.75, 19.25]);
        let got = chamfer_shape(b, f, &mut budget, stop);
        (got, budget.used())
    };
    let stop = Stop::new();
    let (few, many) = (holed(20), holed(80));
    let (got, used) = look(&few, u64::MAX, &stop);
    assert_eq!(short(&got.unwrap()), EQUAL);
    let (got, more) = look(&many, u64::MAX, &stop);
    assert_eq!(short(&got.unwrap()), EQUAL);
    assert!(more > 2 * used && more < 8 * used, "{used} {more}");
    assert!(look(&few, used, &stop).0.is_ok());
    for grant in [0, 1, used / 3, used / 2, used - 1] {
        let (got, _) = look(&few, grant, &stop);
        assert!(
            matches!(got, Err(BodyqError::Exhausted { .. })),
            "{grant}: {got:?}"
        );
    }
    stop.set();
    let (got, used) = look(&few, u64::MAX, &stop);
    assert!(
        matches!(got, Err(BodyqError::Cancelled)) && used == 0,
        "{got:?} {used}"
    );
    // and one set on the way, from another thread: a stop, or too late. One at least falls inside.
    let inside = (0..2000).any(|i| {
        let stop = Stop::new();
        let (got, used) = std::thread::scope(|on| {
            on.spawn(|| {
                std::thread::sleep(std::time::Duration::from_micros(20 * i));
                stop.set();
            });
            look(&many, u64::MAX, &stop)
        });
        match got {
            Ok(got) => {
                assert_eq!((short(&got).as_str(), used), (EQUAL, more));
                false
            }
            Err(BodyqError::Cancelled) => {
                assert!(used < more, "{used} {more}");
                used > 0
            }
            Err(e) => panic!("{e:?}"),
        }
    });
    assert!(inside);
}

/// Whichever piece of a split strip is asked, the two faces and their sizes are the same.
#[test]
fn each_piece_of_a_split_strip_says_the_same() {
    let b = along_x(&[
        [1.5, 20.0],
        [1.0, 19.5],
        [0.0, 18.5],
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 20.0],
    ]);
    let [one, two] = [[20.0, 1.25, 19.75], [20.0, 0.5, 19.0]].map(|p| {
        let StripShape::Chamfer(c) = read(&b, face_at(&b, p)) else {
            panic!("{p:?}");
        };
        c
    });
    assert_eq!(one.sides, two.sides);
    assert_eq!((one.strip.len(), one.width), (2, two.width));
}

/// A strip cut by 1.5 whose two pieces lie on one net says the same whichever piece is asked, and so does its mirror
/// image: with a bulge on the one piece and a far smaller one, or none, on the other, and with neither. The greater bulge
/// lies between two of the places that are read, or under one. Beside a top that no motion carries into itself the places
/// decide, and there too a bulge under one is found from both pieces, the flat one as well, which is read as a plane.
#[test]
fn a_bulge_on_one_piece_of_a_split_strip_is_met_from_both() {
    let along = clamped(2, &[]);
    let mut wrong = Vec::new();
    // the knots that hold the bulge, and whether they hold a place, also in the mirror image
    let windows = [
        ([0.27, 0.295, 0.32, 0.345, 0.37], false),
        ([0.355, 0.38, 0.405, 0.43, 0.455], true),
    ];
    for (waved, (window, under), part, mirrored) in windows.into_iter().flat_map(|w| {
        [0.47, 0.5].into_iter().flat_map(move |part| {
            [(false, false), (false, true), (true, false), (true, true)]
                .map(|(waved, mirrored)| (waved, w, part, mirrored))
        })
    }) {
        // where the pieces part, as a part of the way from the top
        let mut inner = window.to_vec();
        inner.extend([part; 3]);
        let (mut at, mut less, mut parted) = (4, 10, part);
        if mirrored {
            inner = inner.iter().rev().map(|k| 1.0 - k).collect();
            (at, less, parted) = (11 - at, 11 - less, 1.0 - part);
        }
        let across = clamped(3, &inner);
        let on = |v: f64| [1.5 * (1.0 - v), 20.0 - 1.5 * v];
        let b = along_x(&[
            on(0.0),
            on(parted),
            on(1.0),
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, 20.0],
        ]);
        let b = if waved { waved_top(&b, 1.5) } else { b };
        let pieces = [0.5 * parted, 0.5 * (1.0 + parted)].map(|v| {
            let [y, z] = on(v);
            face_at(&b, [20.0, y, z])
        });
        for (big, small) in [(0.06, 0.0004), (0.06, 0.0), (0.0, 0.0)] {
            let off = |i: usize, j: usize| match (i, j) {
                (1, j) if j == at => big,
                (1, j) if j == less => small,
                _ => 0.0,
            };
            let b = pieces.iter().fold(b.clone(), |b, &f| {
                strip_on_net(&b, f, 1.5, [&along, &across], off)
            });
            let said = pieces.map(|f| {
                let got = read(&b, f);
                (short(&got), sampled(&got))
            });
            let name = format!("{waved} {inner:?} {big} {small}: {said:?}");
            if said[0] != said[1] {
                wrong.push(format!("by the pick: {name}"));
            }
            let (what, marked) = &said[0];
            if big > 0.0 && (under || !waved) {
                if what != "other" {
                    wrong.push(format!("missed: {name}"));
                }
            } else if *marked != Some(waved) {
                wrong.push(format!("lost, or not marked: {name}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{}: {wrong:#?}", wrong.len());
}

/// `b` with the plane `faces` all on one net over the run 0 to 40 and the way `across` from `from`, both ways of degree 4
/// in two halves. `off` moves the pole of a row along x and a column.
pub fn sheet_on_net(
    b: &Brep,
    faces: &[FaceId],
    [from, across]: [Vec3; 2],
    off: impl Fn(usize, usize) -> Vec3,
) -> Brep {
    let halves = clamped(4, &[0.5; 4]);
    let mut draft = b.edit();
    for &f in faces {
        let Surface::Plane(was) = b.face(f).unwrap().surface() else {
            panic!("a plane");
        };
        // the net looks the way the plane did
        let x = Vec3::new(1.0, 0.0, 0.0);
        let back = x.cross(across).dot(was.frame().z().as_vec()) < 0.0;
        let mut net = Vec::new();
        for i in 0..9 {
            let i = if back { 8 - i } else { i };
            for j in 0..9 {
                let p = from + x * (5.0 * i as f64) + across * (j as f64 / 8.0) + off(i, j);
                net.push([p.x, p.y, p.z]);
            }
        }
        let net = Net::new(9, 9, net).unwrap();
        let net = NurbsSurface::new(halves.clone(), halves.clone(), net, None).unwrap();
        draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(net));
    }
    finished(draft, faces)
}

/// A face beside the strip that is split in two stays one side, and the answer is proved only where the motion carries both
/// pieces. Where both lie on one net that bulges on one of them, the strip keeps its shape and its sizes, and the answer is
/// read. So with the top parted along the run, whichever corner its outline starts at, with the top parted across the run,
/// whichever half bulges, and with a strip on the far edge whose other wall is parted. Flat pieces change nothing.
#[test]
fn a_side_in_pieces_is_proved_only_where_all_of_them_are_carried() {
    let v = |x: f64, y: f64, z: f64| Vec3::new(x, y, z);
    let mut wrong = Vec::new();
    let mut look = |name: String, b: &Brep, want: bool| {
        let got = read(b, face_at(b, [20.0, 0.75, 19.25]));
        let StripShape::Chamfer(c) = &got else {
            wrong.push(format!("{name}: {got:?}"));
            return;
        };
        let mut widths = c.sides.each_ref().map(|s| s.width.mm());
        widths.sort_by(f64::total_cmp);
        let near = |a: f64, b: f64| (a - b).abs() < 1e-6;
        if short(&got) != EQUAL
            || !near(widths[0], 20.0)
            || !near(widths[1], 30.0)
            || c.sides.iter().map(|s| s.faces.len()).max() != Some(2)
            || c.sampled != want
        {
            wrong.push(format!("{name}: {c:?}"));
        }
    };
    let top = [v(0.0, 1.5, 20.0), v(0.0, 28.5, 0.0)];
    let mut outline = [
        [1.5, 20.0],
        [0.0, 18.5],
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 20.0],
        [15.75, 20.0],
    ];
    for turn in 0..outline.len() {
        let b = along_x(&outline);
        let lid = [8.0, 22.0].map(|y| face_at(&b, [20.0, y, 20.0]));
        look(format!("along, {turn}, planes"), &b, false);
        for up in [0.0, 0.8] {
            let bulge = |i: usize, j: usize| v(0.0, 0.0, if (i, j) == (4, 6) { up } else { 0.0 });
            let b = sheet_on_net(&b, &lid, top, bulge);
            look(format!("along, {turn}, {up}"), &b, up > 0.0);
        }
        outline.rotate_left(1);
    }
    let cut = Surface::Plane(Plane::new(frame(
        [20.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    )));
    let whole = bevelled(1.5, 1.5);
    let lid = [face_at(&whole, [20.0, 15.0, 20.0])];
    let b = with_cx(|cx| split_faces(&whole, &lid, &[Tool::Surface(&cut)], cx))
        .unwrap()
        .body;
    let lid = [10.0, 30.0].map(|x| face_at(&b, [x, 15.0, 20.0]));
    look("across, planes".to_owned(), &b, false);
    for (row, up) in [(2, 0.0), (2, 0.8), (6, 0.8)] {
        let bulge = |i: usize, j: usize| v(0.0, 0.0, if (i, j) == (row, 6) { up } else { 0.0 });
        let b = sheet_on_net(&b, &lid, top, bulge);
        look(format!("across, {row}, {up}"), &b, up > 0.0);
    }
    // the strip on the far edge gives the top its full width back, by the wall's upper piece; here the top is whole
    let b = along_x(&[
        [1.5, 20.0],
        [0.0, 18.5],
        [0.0, 9.25],
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 9.25],
        [30.0, 18.5],
        [28.5, 20.0],
    ]);
    let wall = [14.0, 4.0].map(|z| face_at(&b, [20.0, 30.0, z]));
    look("far, planes".to_owned(), &b, false);
    for up in [0.0, 0.8] {
        let bulge = |i: usize, j: usize| v(0.0, if (i, j) == (4, 6) { up } else { 0.0 }, 0.0);
        let way = [v(0.0, 30.0, 18.5), v(0.0, 0.0, -18.5)];
        let b = sheet_on_net(&b, &wall, way, bulge);
        look(format!("far, {up}"), &b, up > 0.0);
    }
    assert!(wrong.is_empty(), "{}: {wrong:#?}", wrong.len());
}

/// A bar 20 long with the regular or cut section `at`, and what each of its long faces is.
fn bar(at: &[[f64; 2]]) -> Vec<String> {
    let b = along_x(at);
    b.faces()
        .filter(|f| {
            let x = |u: scx_brep::Use<'_>| u.edge().start().point().x;
            let x: Vec<f64> = f.uses().map(x).collect();
            x.iter().any(|a| (a - x[0]).abs() > 1.0)
        })
        .map(|f| short(&read(&b, f.id())))
        .collect()
}

/// On a regular hexagonal bar every face cuts a third off both of its neighbours, and so does each of them
/// off it: none is a chamfer of the others, nor is one on a regular octagonal bar. On a square bar 10 wide
/// with its edges cut by `c` the cuts are `c * 2^0.5` wide and the lands between them `10 - 2 c`, which is a
/// cut by `(10 - 2 c) / 2^0.5` off the square turned by 45 degrees. The narrower ones of the two are the chamfers.
#[test]
fn a_bar_of_equal_faces_has_no_chamfer() {
    let hexagon: Vec<[f64; 2]> = (0..6)
        .map(|k| f64::from(k) * PI / 3.0)
        .map(|a| [10.0 * fmath::cos(a), 10.0 * fmath::sin(a)])
        .collect();
    assert_eq!(bar(&hexagon), ["side by side"; 6]);
    // each says between which two it lies, and the bar's ends are not among them
    let b = along_x(&hexagon);
    let ends = [0.0, 40.0].map(|x| face_at(&b, [x, 0.0, 0.0]));
    for f in b.faces().filter(|f| !ends.contains(&f.id())) {
        let StripShape::Unclear { between, .. } = read(&b, f.id()) else {
            panic!("{:?}", f.id());
        };
        let beside: Vec<FaceId> = f
            .uses()
            .flat_map(|u| b.edge_faces(u.edge().id()))
            .filter(|g| *g != f.id() && !ends.contains(g))
            .collect();
        let mut named = between.concat().concat();
        named.sort_unstable();
        let mut want = beside;
        want.sort_unstable();
        assert_eq!((between.len(), named), (1, want));
    }
    let square = |c: f64| {
        let (w, v) = (10.0, 10.0 - c);
        bar(&[
            [c, 0.0],
            [v, 0.0],
            [w, c],
            [w, v],
            [v, w],
            [c, w],
            [0.0, v],
            [0.0, c],
        ])
    };
    assert_eq!(square(10.0 / (2.0 + 2f64.sqrt())), ["side by side"; 8]);
    for c in [1.0, 2.0, 2.92, 2.94, 3.0, 3.3] {
        let got = square(c);
        let land = (10.0 - 2.0 * c) / 2f64.sqrt();
        let back = if c * 2f64.sqrt() < 10.0 - 2.0 * c {
            c
        } else {
            land
        };
        let want = format!("{back:.4} {back:.4}");
        // beside a cut of less than 2.5 a land is over a third of it, and no strip at all
        let rest = if c < 2.5 { "other" } else { "side by side" };
        let count = |x: &str| got.iter().filter(|g| *g == x).count();
        assert_eq!((count(&want), count(rest)), (4, 4), "{c}: {got:?}");
    }
    // one edge cut alone is a chamfer on both sides of that place, and no other face is taken for a strip
    for (c, want) in [
        (0.5, "0.5000 0.5000"),
        (2.92, "2.9200 2.9200"),
        (2.94, "2.9400 2.9400"),
        (3.3, "3.3000 3.3000"),
    ] {
        let one = bar(&[[c, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0], [0.0, c]]);
        let known: Vec<_> = one.iter().filter(|g| *g != "other").collect();
        assert_eq!(known, [want], "{c}");
    }
}

/// The top round a bore of 4 in the box 40 x 30 is `20 / cos a - 4` or `15 / sin a - 4` wide from the virtual
/// edge: below 16.0368 on half of the turn. A third of that, and 1 in 1000 more, is 5.35095. One part in fifty beside it the
/// answer is the same wherever the bore's seam lies. One in a thousand beside it that hangs on a few hundredths of the turn,
/// which the sections read don't bound: it is uncertain there, or right.
#[test]
fn a_seam_changes_nothing_close_to_the_limit() {
    for (d, want, near) in [
        (5.24, "5.2400 5.2400", false),
        (5.3456, "5.3456 5.3456", true),
        (5.3563, "wide", true),
        (5.46, "wide", false),
    ] {
        for turn in [0.0, 0.3, 0.6131, 0.9, 1.226, PI / 2.0, 1.9, PI] {
            let x = [fmath::cos(turn), fmath::sin(turn), 0.0];
            let f = frame([20.0, 15.0, -1.0], [0.0, 0.0, 1.0], x);
            let bore = with_cx(|cx| scx_make::cylinder(&f, mm(4.0), mm(30.0), cx).unwrap().body);
            let b = cut(&block([0.0; 3], [40.0, 30.0, 20.0]), &bore);
            let (c, s) = (fmath::cos(turn + 1.0), fmath::sin(turn + 1.0));
            let b = chamfer(&b, &[[20.0 + 4.0 * c, 15.0 + 4.0 * s, 20.0]], d);
            let m = 4.0 + 0.5 * d;
            let f = face_at(&b, [20.0 + m * c, 15.0 + m * s, 20.0 - 0.5 * d]);
            let got = short(&read(&b, f));
            assert!(
                got == want || (near && got == "uncertain"),
                "{d}, {turn}: {got}"
            );
        }
    }
}

/// On a part with one chamfer no other face is taken for one, or said to be unclear.
#[test]
fn no_other_face_is_a_strip() {
    let mut seen = 0;
    for s in shapes() {
        let once =
            s.name.starts_with("plate 3, 0.8 once") || s.name.starts_with("plate 3, 0.3 once");
        let one =
            s.name.starts_with("box") || s.name.ends_with("rim") || s.name.starts_with("inside");
        if !(once || one) {
            continue;
        }
        seen += 1;
        let StripShape::Chamfer(c) = read(&s.body, face_at(&s.body, s.strip)) else {
            panic!("{}", s.name);
        };
        for f in s.body.faces().filter(|f| !c.strip.contains(&f.id())) {
            let got = short(&read(&s.body, f.id()));
            // the slot and the hole at the edge part the strip: each piece is the chamfer
            let parted =
                ["box 1.5, slot", "box 1.5, hole"].contains(&s.name.as_str()) && got == EQUAL;
            assert!(got == "other" || parted, "{}, {:?}: {got}", s.name, f.id());
        }
    }
    assert_eq!(seen, 14);
}

/// A strip cut by `d` whose setbacks change by `spread` over its 40 mm: the wedge runs across at a slant, and
/// takes from the top at one end what it leaves at the other.
fn small(d: f64, spread: f64) -> Brep {
    let e = spread / 40.0;
    let f = frame([20.0, 0.0, 0.0], [1.0, e, 0.0], [-e, 1.0, 0.0]);
    let wedge = polygon(&[[d, 20.0], [d + 5.0, 25.0], [-5.0, 25.0], [-5.0, 15.0 - d]]);
    let wedge = extrude_in(&f, wedge, Vec::new(), -50.0, 50.0);
    cut(&block([0.0; 3], [40.0, 30.0, 20.0]), &wedge)
}

/// A setback of 0.005 may change by the resolution, 1e-5, and by no more, whichever way it widens, on the exact
/// part, its mirror image and the spline copies of both: a part in a thousand of it would be less. One of 1.5
/// may change by 0.0015.
#[test]
fn a_small_setback_may_change_by_the_resolution_alone() {
    let mirror = Affine::reflection(Point3::new(3.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let mut wrong = Vec::new();
    for (d, spread, known) in [
        (0.005, 0.0, true),
        (0.005, 0.000_009_9, true),
        (0.005, 0.000_010_1, false),
        (0.005, 0.000_035, false),
        (0.005, 0.000_041, false),
        (1.5, 0.001_45, true),
        (1.5, 0.001_55, false),
    ] {
        for spread in [spread, -spread] {
            let b = small(d, spread);
            let net = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
            let m = put(&b, &mirror);
            let net_m = put(&net, &mirror);
            let z = 20.0 - 0.5 * d;
            for (how, b, x) in [
                ("exact", &b, 20.0),
                ("spline", &net, 20.0),
                ("mirrored", &m, -14.0),
                ("mirrored spline", &net_m, -14.0),
            ] {
                let got = read(b, face_at(b, [x, 0.5 * d, z]));
                let right = if known {
                    matches!(got, StripShape::Chamfer(_))
                } else {
                    got == StripShape::Other
                };
                if !right {
                    wrong.push(format!("{d}, {spread}, {how}: {got:?}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Where a strip's edge lies so far off its faces that its setback may change by more than is allowed, nothing can
/// be told. The edge is 4.5e-6 over the top, and 3.2e-6 off the strip.
#[test]
fn an_edge_off_its_faces_leaves_a_small_strip_uncertain() {
    for (off, want) in [(0.0, "0.0050 0.0050"), (4.5e-6, "uncertain")] {
        let b = small(0.005, 0.0);
        let strip = face_at(&b, [20.0, 0.0025, 19.9975]);
        let top = face_at(&b, [20.0, 15.0, 20.0]);
        let b = curved(&b, between(&b, strip, top), |p, q| {
            let lift = |p: Point3| [p.x, p.y, p.z + off];
            let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            NurbsCurve::new(knots, vec![lift(p), lift(q)], None).unwrap()
        });
        assert_eq!(short(&read(&b, strip)), want, "{off}");
    }
}

/// The far edge of the far strip written a little off its faces, at 45 places round the limit: no answer, near or far, in
/// either order, is on the other side of the limit than the planes. They meet 0.010012 from the corner of a face 0.03
/// wide, over the third, then 0.010008, under it.
#[test]
fn a_setback_read_near_the_limit_is_never_on_the_wrong_side() {
    for (cut, never) in [(0.010_012, EQUAL_OR_NOT), (0.010_008, "wide")] {
        let profile = [
            [0.0, 0.0],
            [0.03, 0.0],
            [0.03, 0.1 - cut],
            [0.03 - cut, 0.1],
            [0.009, 0.1],
            [0.0, 0.091],
        ];
        let b = along_x(&profile);
        let near = face_at(&b, [20.0, 0.0045, 0.0955]);
        let far = face_at(&b, [20.0, 0.03 - 0.5 * cut, 0.1 - 0.5 * cut]);
        let top = face_at(&b, [20.0, 0.015, 0.1]);
        let mut told = 0;
        for k in 0..45 {
            let (y, z) = (f64::from(k % 9 - 4) * 1.5e-6, f64::from(k / 9 - 2) * 0.9e-6);
            let b = written_off(&b, between(&b, far, top), y, z);
            let mut first = None;
            for order in [[near, far], [far, near]] {
                let mut reader = ChamferShapes::new(&b);
                let mut got = order.map(|f| {
                    let shape = reader.shape(f, &mut Budget::unlimited(), &Stop::new());
                    let shape = shape.unwrap();
                    let said = match shape {
                        StripShape::Chamfer(_) => EQUAL_OR_NOT.to_string(),
                        _ => short(&shape),
                    };
                    assert_ne!(said, never, "{cut}, {y:e} {z:e}, {f:?} of {order:?}");
                    (f, said)
                });
                got.sort();
                told += usize::from(got.iter().all(|g| g.1 != "uncertain"));
                assert_eq!(
                    first.get_or_insert_with(|| got.clone()),
                    &got,
                    "{cut}, {y:e} {z:e}"
                );
            }
        }
        // the edge in its place is told
        assert!(told >= 2, "{cut}: {told}");
    }
}

const EQUAL_OR_NOT: &str = "a chamfer";

/// `b` with its straight edge `e` written `y` and `z` away from where its faces meet.
fn written_off(b: &Brep, e: EdgeId, y: f64, z: f64) -> Brep {
    curved(b, e, |p, q| {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let lift = |p: Point3| [p.x, p.y + y, p.z + z];
        NurbsCurve::new(knots, vec![lift(p), lift(q)], None).unwrap()
    })
}

/// What `faces` of `b` are, asked in both orders by one reader and each by a new one: one answer.
fn asked(b: &Brep, faces: [FaceId; 2]) -> [String; 2] {
    let say = |shape: StripShape| match shape {
        StripShape::Chamfer(_) => EQUAL_OR_NOT.to_owned(),
        shape => short(&shape),
    };
    let once = faces.map(|f| say(read(b, f)));
    for order in [[0, 1], [1, 0]] {
        let mut reader = ChamferShapes::new(b);
        for k in [order[0], order[1], order[0]] {
            let shape = reader.shape(faces[k], &mut Budget::unlimited(), &Stop::new());
            assert_eq!(say(shape.unwrap()), once[k], "{order:?}, {k}");
        }
    }
    once
}

/// Where what lies beyond the face's far edge doesn't count to its width, the face ends at that edge, and is as wide
/// as the edge is sure. The top is 0.018 wide from the near strip's virtual edge to a far strip of 0.012, which is over
/// the third of 0.03, or to a plain edge. Both limits, from both sides, with the far edge in its place and
/// 3e-6 and 4.5e-6 off it, and the mirror image of each: the answer is that of the planes, or uncertain.
#[test]
fn a_width_that_ends_at_an_edge_is_as_sure_as_the_edge() {
    let mut wrong = Vec::new();
    for (strip, mirrored) in [(true, false), (true, true), (false, false), (false, true)] {
        let wide = if strip { 0.03 } else { 0.018 };
        for (a, right) in [
            (0.006_005, EQUAL_OR_NOT),
            (0.006_007, "wide"),
            (0.009_008, "wide"),
            (0.009_010, "other"),
        ] {
            let mut profile = vec![[0.0, 0.0], [wide, 0.0]];
            if strip {
                profile.extend([[wide, 0.088], [0.018, 0.1]]);
            } else {
                profile.push([wide, 0.1]);
            }
            profile.extend([[a, 0.1], [0.0, 0.1 - a]]);
            if mirrored {
                for p in &mut profile {
                    p[0] = wide - p[0];
                }
                profile.reverse();
            }
            let b = along_x(&profile);
            let y = |y: f64| if mirrored { wide - y } else { y };
            let near = face_at(&b, [20.0, y(0.5 * a), 0.1 - 0.5 * a]);
            let top = face_at(&b, [20.0, y(0.012), 0.1]);
            let far = if strip {
                face_at(&b, [20.0, y(0.024), 0.094])
            } else {
                face_at(&b, [20.0, y(wide), 0.05])
            };
            for off in [0.0, 3e-6, 4.5e-6, -3e-6, -4.5e-6] {
                let side = if mirrored { -off } else { off };
                let b = written_off(&b, between(&b, far, top), side, 0.0);
                let [got, _] = asked(&b, [near, far]);
                // further out the face reads wider: what is over a limit could fall under it
                let over = matches!(a, 0.006_007 | 0.009_010);
                let ok = if off == 0.0 {
                    got == right
                } else if over == (off > 0.0) {
                    got == "uncertain"
                } else {
                    got == right
                };
                if !ok {
                    wrong.push(format!("{strip} {mirrored} {a} {off:e}: {got}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The same as a line.
fn line_off(b: &Brep, e: EdgeId, y: f64, z: f64) -> Brep {
    let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
        panic!("a curve");
    };
    let [p, q] = [interval.min(), interval.max()].map(|t| {
        let p = curve.point(t);
        Point3::new(p.x, p.y + y, p.z + z)
    });
    let line = Line::through(p, q).unwrap();
    on_curve(b, e, Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap())
}

/// The edge where a round of 15.015 runs out into a wall 30 high, written 3e-6 and 1.5e-5 off along the wall, both ways, as a line
/// and as a spline, in five sizes, on the exact part and on its spline copy. A round counts to the wall up to half of it, 15.015 with the 1 in 1000: one
/// 1e-6 smaller does, one 1e-6 bigger does not. The answer for the bevel above is that of the faces, or uncertain.
#[test]
fn a_round_ends_where_it_runs_into_the_face_and_not_where_its_edge_is_written() {
    let (mut wrong, mut open) = (Vec::new(), 0);
    for scale in [1.0, 0.1, 0.01, 5e-4, 1e-4] {
        for (a, past, right) in [
            (8.0, -1e-6, EQUAL_OR_NOT),
            (8.0, 1e-6, "other"),
            (6.0, -1e-6, EQUAL_OR_NOT),
            (6.0, 1e-6, "wide"),
        ] {
            let (a, h) = (a * scale, 30.0 * scale);
            let r = 15.015 * scale + past;
            let bar = along_x(&[
                [a, h],
                [0.0, h - a],
                [0.0, 0.0],
                [2.0 * h, 0.0],
                [2.0 * h, h],
            ]);
            let b = fillet(&bar, &[[20.0, 0.0, 0.0]], r);
            let net = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
            for (kind, b) in [("exact", b), ("net", net)] {
                let strip = face_at(&b, [20.0, 0.5 * a, h - 0.5 * a]);
                let wall = face_at(&b, [20.0, 0.0, 0.5 * (r + h - a)]);
                let s = r * (1.0 - 0.5f64.sqrt());
                let e = between(&b, wall, face_at(&b, [20.0, s, s]));
                // a net ends at the edge, and a pcurve on it is not fitted to one 1.5e-5 away
                let offs = [0.0, 3e-6, -3e-6, 1.5e-5, -1.5e-5];
                let offs = if kind == "net" { &offs[..3] } else { &offs };
                for &off in offs {
                    for (how, b) in [
                        ("line", line_off(&b, e, 0.0, off)),
                        ("spline", written_off(&b, e, 0.0, off)),
                    ] {
                        let [got, _] = asked(&b, [strip, wall]);
                        open += usize::from(got == "uncertain");
                        if got != right && (off == 0.0 || got != "uncertain") {
                            wrong.push(format!("{scale} {a} {past:e} {off:e} {kind} {how}: {got}"));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
    // of 320, those where the round could be on either side of the limit
    println!("uncertain: {open}");
    assert!(open >= 80, "{open}");
}

/// What `asked` says of the bevel `strip` with the wall's edge `e` written `y` and `z` off, as a line and as a spline.
fn both_ways(b: &Brep, e: EdgeId, [y, z]: [f64; 2], faces: [FaceId; 2]) -> [String; 2] {
    [line_off(b, e, y, z), written_off(b, e, y, z)].map(|b| {
        let [got, _] = asked(&b, faces);
        got
    })
}

/// The edge where a round runs out into a wall, written off along the wall and off it at once. Each error alone says where the
/// round ends; together the edge is a little off both faces at a small angle to both, as a strip's would be. The round is still
/// one, and counts up to half of the wall. First a wall 0.012 high with a round of 0.006005, one millionth under the limit, and
/// a bevel of 0.0032. Then the limits of the test above in its five sizes.
#[test]
fn a_round_is_not_taken_for_a_strip_where_its_edge_is_off_both_ways() {
    let mut wrong = Vec::new();
    let b = along_x(&[
        [0.0032, 0.012],
        [0.0, 0.0088],
        [0.0, 0.0],
        [0.024, 0.0],
        [0.024, 0.012],
    ]);
    let r = 0.006_005;
    let b = fillet(&b, &[[20.0, 0.0, 0.0]], r);
    let strip = face_at(&b, [20.0, 0.0016, 0.0104]);
    let wall = face_at(&b, [20.0, 0.0, 0.007]);
    let s = r * (1.0 - 0.5f64.sqrt());
    let e = between(&b, wall, face_at(&b, [20.0, s, s]));
    for y in [0.0, 1e-7, -1e-7, 1e-6, -1e-6] {
        for z in [0.0, 7e-6, -7e-6] {
            for got in both_ways(&b, e, [y, z], [strip, wall]) {
                let sure = y == 0.0 && z == 0.0;
                if got != EQUAL_OR_NOT && (sure || got != "uncertain") {
                    wrong.push(format!("{y:e} {z:e}: {got}"));
                }
            }
        }
    }
    let (mut open, mut all) = (0, 0);
    for scale in [1.0, 0.1, 0.01, 5e-4, 1e-4] {
        for (a, past, right) in [
            (8.0, -1e-6, EQUAL_OR_NOT),
            (8.0, 1e-6, "other"),
            (6.0, -1e-6, EQUAL_OR_NOT),
            (6.0, 1e-6, "wide"),
        ] {
            let (a, h) = (a * scale, 30.0 * scale);
            let r = 15.015 * scale + past;
            let bar = along_x(&[
                [a, h],
                [0.0, h - a],
                [0.0, 0.0],
                [2.0 * h, 0.0],
                [2.0 * h, h],
            ]);
            let b = fillet(&bar, &[[20.0, 0.0, 0.0]], r);
            let net = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
            for (kind, b) in [("exact", b), ("net", net)] {
                let strip = face_at(&b, [20.0, 0.5 * a, h - 0.5 * a]);
                let wall = face_at(&b, [20.0, 0.0, 0.5 * (r + h - a)]);
                let s = r * (1.0 - 0.5f64.sqrt());
                let e = between(&b, wall, face_at(&b, [20.0, s, s]));
                // a pcurve on a net is not fitted to an edge 1.5e-5 away
                let most = if kind == "net" { 2 } else { 3 };
                let offs = [(1e-7, 7e-6), (1e-6, 3e-6), (4e-6, 1.5e-5)];
                for (y, z) in offs.into_iter().take(most) {
                    for [y, z] in [[y, z], [-y, z], [y, -z], [-y, -z]] {
                        for got in both_ways(&b, e, [y, z], [strip, wall]) {
                            all += 1;
                            open += usize::from(got == "uncertain");
                            if got != right && got != "uncertain" {
                                wrong.push(format!(
                                    "{scale} {a} {past:e} {y:e} {z:e} {kind}: {got}"
                                ));
                            }
                        }
                    }
                }
            }
        }
    }
    println!("uncertain: {open} of {all}");
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The same errors on a round of 0.4 of the wall, far from both limits, in the three larger sizes: nothing is left open.
#[test]
fn a_round_far_from_the_limits_is_one_wherever_its_edge_is_written() {
    for scale in [1.0, 0.1, 0.01] {
        let (a, h, r) = (8.0 * scale, 30.0 * scale, 12.0 * scale);
        let bar = along_x(&[
            [a, h],
            [0.0, h - a],
            [0.0, 0.0],
            [2.0 * h, 0.0],
            [2.0 * h, h],
        ]);
        let b = fillet(&bar, &[[20.0, 0.0, 0.0]], r);
        let strip = face_at(&b, [20.0, 0.5 * a, h - 0.5 * a]);
        let wall = face_at(&b, [20.0, 0.0, 0.5 * (r + h - a)]);
        let s = r * (1.0 - 0.5f64.sqrt());
        let e = between(&b, wall, face_at(&b, [20.0, s, s]));
        for y in [0.0, 1e-7, -1e-7, 4e-6, -4e-6] {
            for z in [0.0, 7e-6, -7e-6, 1.5e-5, -1.5e-5] {
                let got = both_ways(&b, e, [y, z], [strip, wall]);
                assert_eq!(got, [EQUAL_OR_NOT; 2], "{scale} {y:e} {z:e}");
            }
        }
    }
}

/// The same round of 0.006005 let into the wall a little, so that it crosses it at an angle just over the one that counts as
/// smooth, 1 in 1000, or just under it. Over it, it is a strip of more than a third of the wall, and doesn't count; under it, a
/// round of less than half, and does. No error of the edge turns one into the other.
#[test]
fn a_round_that_crosses_the_wall_is_a_strip_or_a_round_wherever_its_edge_is_written() {
    let (mut wrong, r) = (Vec::new(), 0.006_005_f64);
    for (sin, right) in [(0.000_95_f64, EQUAL_OR_NOT), (0.001_05, "other")] {
        // the centre stands `r cos` from the wall, and the arc ends on it `r sin` below the centre
        let y = r * (1.0 - sin * sin).sqrt();
        let end = r - r * sin;
        let mut profile = polygon(&[
            [0.0032, 0.012],
            [0.0, 0.0088],
            [0.0, end],
            [y, 0.0],
            [0.024, 0.0],
            [0.024, 0.012],
        ]);
        let p = |y: f64, z: f64| scx_num::vector2d::Point2::new(y, z);
        profile[2] = Segment::arc(p(y, r), p(0.0, end), p(y, 0.0), Sense::Forward);
        let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let b = extrude_in(&f, profile, Vec::new(), 0.0, 40.0);
        let strip = face_at(&b, [20.0, 0.0016, 0.0104]);
        let wall = face_at(&b, [20.0, 0.0, 0.007]);
        let s = r * 0.5f64.sqrt();
        let e = between(&b, wall, face_at(&b, [20.0, y - s, r - s]));
        for z in [0.0, 3e-6, -3e-6, 7e-6, -7e-6] {
            for y in [0.0, 1e-7, -1e-7] {
                for got in both_ways(&b, e, [y, z], [strip, wall]) {
                    let sure = y == 0.0 && z == 0.0;
                    if got != right && (sure || got != "uncertain") {
                        wrong.push(format!("{sin} {y:e} {z:e}: {got}"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A bar only 0.0002 long with a bevel of 0.006, one end of an edge written 1.3e-5 off: the edge leans by more than 1 in 20, and
/// that is its error, not the strip's.
#[test]
fn a_short_strip_is_not_told_from_the_lean_of_an_edge() {
    let (a, w) = (0.006, 0.03);
    let profile = polygon(&[[a, w], [0.0, w - a], [0.0, 0.0], [w, 0.0], [w, w]]);
    let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let b = extrude_in(&f, profile, Vec::new(), 0.0, 2e-4);
    let strip = face_at(&b, [1e-4, 0.5 * a, w - 0.5 * a]);
    let top = face_at(&b, [1e-4, 0.5 * w, w]);
    assert_eq!(asked(&b, [strip, top])[0], EQUAL_OR_NOT);
    for off in [1.3e-5, -1.3e-5] {
        let e = between(&b, strip, top);
        let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
            panic!("a curve");
        };
        let [p, q] = [interval.min(), interval.max()].map(|t| curve.point(t));
        let line = Line::through(p, Point3::new(q.x, q.y + off, q.z)).unwrap();
        let b = on_curve(&b, e, Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap());
        assert_eq!(asked(&b, [strip, top])[0], "uncertain", "{off:e}");
    }
}

/// A plate 10 thick whose end is one half round: its side runs out into the round 18 from the top, and there is no
/// corner to add. A bevel 1 by `a` is known or not by that edge, written in its place or 3e-6 off.
#[test]
fn a_side_that_runs_out_into_a_half_round_ends_where_it_does() {
    let mut wrong = Vec::new();
    for (a, right) in [
        (6.005_999, EQUAL_OR_NOT),
        (6.006_001, "wide"),
        (9.008_999, "wide"),
        (9.009_001, "other"),
    ] {
        let at = [
            [1.0, 23.0],
            [0.0, 23.0 - a],
            [0.0, 5.0],
            [10.0, 5.0],
            [10.0, 23.0],
        ];
        let mut profile = polygon(&at);
        let p = |y: f64, z: f64| scx_num::vector2d::Point2::new(y, z);
        profile[2] = Segment::arc(p(5.0, 5.0), p(0.0, 5.0), p(10.0, 5.0), Sense::Forward);
        let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let b = extrude_in(&f, profile, Vec::new(), 0.0, 40.0);
        let strip = face_at(&b, [20.0, 0.5, 23.0 - 0.5 * a]);
        let side = face_at(&b, [20.0, 0.0, 8.0]);
        let e = between(&b, side, face_at(&b, [20.0, 5.0, 0.0]));
        for off in [0.0, 3e-6, -3e-6] {
            let b = line_off(&b, e, 0.0, off);
            let [got, _] = asked(&b, [strip, side]);
            if got != right && (off == 0.0 || got != "uncertain") {
                wrong.push(format!("{a} {off:e}: {got}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A square bar 0.01 wide, its edges cut so that the cuts and the lands left between them are alike: no cut is a
/// chamfer, wherever the edge beside it is written.
#[test]
fn strips_side_by_side_are_not_told_apart_by_an_edge_off_its_place() {
    let (w, c) = (0.01, 0.002_928_5);
    let b = along_x(&[
        [c, 0.0],
        [w - c, 0.0],
        [w, c],
        [w, w - c],
        [w - c, w],
        [c, w],
        [0.0, w - c],
        [0.0, c],
    ]);
    let cut = face_at(&b, [20.0, 0.5 * c, w - 0.5 * c]);
    let land = face_at(&b, [20.0, 0.5 * w, w]);
    for off in [0.0, 3e-6, 4.5e-6, -3e-6, -4.5e-6] {
        let b = written_off(&b, between(&b, cut, land), off, 0.0);
        for got in asked(&b, [cut, land]) {
            assert_ne!(got, EQUAL_OR_NOT, "{off:e}");
        }
    }
}

/// A strip on the far edge of the top that can't be told leaves the near one untold too: it may be added to the top's
/// width or not, and the near strip's share is 0.45 or 0.3 with it. Asked in either order, by one reader or by two.
#[test]
fn an_uncertain_strip_on_the_far_edge_leaves_the_near_one_uncertain() {
    let profile = [
        [0.0, 0.0],
        [0.03, 0.0],
        [0.03, 0.089_988],
        [0.019_988, 0.1],
        [0.009, 0.1],
        [0.0, 0.091],
    ];
    for (lifted, want) in [(false, "wide"), (true, "uncertain")] {
        let b = along_x(&profile);
        let near = face_at(&b, [20.0, 0.0045, 0.0955]);
        let far = face_at(&b, [20.0, 0.024_994, 0.094_994]);
        let top = face_at(&b, [20.0, 0.015, 0.1]);
        let b = if lifted {
            written_off(&b, between(&b, far, top), 4.5e-6, 1.8e-6)
        } else {
            b
        };
        for order in [[near, far], [far, near]] {
            let mut reader = ChamferShapes::new(&b);
            for f in order {
                let once = reader
                    .shape(f, &mut Budget::unlimited(), &Stop::new())
                    .unwrap();
                assert_eq!(short(&once), want, "{lifted}, {f:?} of {order:?}");
                assert_eq!(short(&read(&b, f)), want, "{lifted}, {f:?}");
            }
        }
    }
}

fn between(b: &Brep, f: FaceId, g: FaceId) -> EdgeId {
    b.face(f)
        .unwrap()
        .uses()
        .map(|u| u.edge().id())
        .find(|e| b.edge_faces(*e).contains(&g))
        .unwrap()
}

/// `b` with the straight edge `e` on the curve that `make` draws from its start to its end.
fn curved(b: &Brep, e: EdgeId, make: impl Fn(Point3, Point3) -> NurbsCurve<3>) -> Brep {
    let edge = b.edge(e).unwrap();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        panic!("a curve");
    };
    let new = make(curve.point(interval.min()), curve.point(interval.max()));
    let interval = new.domain();
    on_curve(b, e, Curve::Nurbs(Arc::new(new)), interval)
}

fn on_curve(b: &Brep, e: EdgeId, curve: Curve, interval: Extent1d) -> Brep {
    let mut draft = b.edit();
    draft.edge_mut(e).unwrap().shape = EdgeShape::Curve { interval, curve };
    finished(draft, &b.edge_faces(e))
}

/// `draft` with new pcurves on `faces`.
fn finished(mut draft: Draft, faces: &[FaceId]) -> Brep {
    let doc = Document::default();
    for &f in faces {
        draft
            .write_pcurves_fitting(
                f,
                &doc,
                Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
    }
    draft.finish(&doc).unwrap().0
}

/// A slot along the strip leaves 2.8 of the top over a part of the run: a strip of 1.5 is a chamfer where that is
/// the last or the first 40 % of it, and none where it is 60 %. The strip's edges written as rational lines,
/// whose parameter runs through that part in a seventh or in six sevenths of its way, say the same.
#[test]
fn the_greater_part_of_the_run_goes_by_length() {
    for (x, want) in [
        ([24.0, 50.0], EQUAL),
        ([-10.0, 16.0], EQUAL),
        ([16.0, 50.0], "other"),
        ([-10.0, 24.0], "other"),
    ] {
        let slot = block([x[0], 2.8, 15.0], [x[1] - x[0], 4.0, 10.0]);
        let b = cut(&bevelled(1.5, 1.5), &slot);
        let strip = face_at(&b, [20.0, 0.75, 19.25]);
        assert_eq!(short(&read(&b, strip)), want, "{x:?}");
        let on = [[20.0, 2.0, 20.0], [20.0, 0.0, 9.0]].map(|p| face_at(&b, p));
        for weights in [[1.0, 9.0], [9.0, 1.0], [1.0, 1e4]] {
            let mut b = b.clone();
            for f in on {
                b = curved(&b, between(&b, strip, f), |p, q| {
                    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
                    let ends = [p, q].map(|p| [p.x, p.y, p.z]);
                    NurbsCurve::new(knots, ends.to_vec(), Some(weights.to_vec())).unwrap()
                });
            }
            let got = short(&read(&b, strip));
            assert_eq!(got, want, "{x:?}, {weights:?}");
        }
    }
}

/// A strip whose section swings to both sides of the straight line, and crosses it in the middle, is none. It runs
/// out into the straight one at both ends, so that all its edges stay.
#[test]
fn a_strip_with_an_s_section_is_no_chamfer() {
    let b = bevelled(1.5, 1.5);
    let strip = face_at(&b, [20.0, 0.75, 19.25]);
    for (swing, want) in [(0.0, EQUAL), (0.1, "other"), (-0.1, "other")] {
        let mut across = [(1.5, 0.0), (1.0, swing), (0.5, -swing), (0.0, 0.0)];
        // the net looks the way the plane did
        let Surface::Plane(was) = b.face(strip).unwrap().surface() else {
            panic!("a plane");
        };
        if was.frame().z().as_vec().y < 0.0 {
            across.reverse();
        }
        let net = [(0.0, 0.0), (20.0, 1.0), (40.0, 0.0)]
            .iter()
            .flat_map(|&(x, k)| across.map(|(y, s)| [x, y - k * s, 18.5 + y + k * s]))
            .collect();
        let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let net = NurbsSurface::new(ku, kv, Net::new(3, 4, net).unwrap(), None).unwrap();
        let mut draft = b.edit();
        draft.face_mut(strip).unwrap().surface = Surface::Nurbs(Arc::new(net));
        let b = finished(draft, &[strip]);
        assert_eq!(short(&read(&b, strip)), want, "{swing}");
    }
}

/// An edge that is a short piece of a spline with many knots costs what the piece has, and the knots inside an edge
/// are paid for one by one: a grant that ends among them ends the look.
#[test]
fn only_the_knots_of_the_piece_are_walked() {
    let b = bevelled(1.5, 1.5);
    let strip = face_at(&b, [20.0, 0.75, 19.25]);
    let top = between(&b, strip, face_at(&b, [20.0, 15.0, 20.0]));
    let n = 20_000_u32;
    // straight along x, `n` spans from `-far` to `40 + far`, of which the edge is the piece from 0 to 40
    let with = |far: f64| {
        let at = |k: u32| -far + (40.0 + 2.0 * far) * f64::from(k) / f64::from(n);
        let mut knots = vec![at(0)];
        knots.extend((0..=n).map(at));
        knots.push(at(n));
        let points = (0..=n).map(|k| [at(k), 1.5, 20.0]).collect();
        let curve = NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap();
        let back = match b.edge(top).unwrap().shape() {
            EdgeShape::Curve { curve, interval } => curve.point(interval.min()).x > 20.0,
            EdgeShape::Collapsed => panic!("a curve"),
        };
        let curve = if back { curve.reversed() } else { curve };
        let (lo, hi) = (curve.domain().min(), curve.domain().max());
        let part = Extent1d::new(lo + far, hi - far).unwrap();
        on_curve(&b, top, Curve::Nurbs(Arc::new(curve)), part)
    };
    let look = |b: &Brep, grant: u64| {
        let mut budget = Budget::new(grant);
        let got = chamfer_shape(b, strip, &mut budget, &Stop::new());
        (got, budget.used())
    };
    let (got, plain) = look(&b, u64::MAX);
    assert_eq!(short(&got.unwrap()), EQUAL);
    let grant = 3 * plain + 9000;
    let (got, used) = look(&with(1e6), grant);
    assert_eq!(short(&got.unwrap()), EQUAL, "{plain} {used}");
    let (got, used) = look(&with(0.0), grant);
    assert!(
        matches!(got, Err(BodyqError::Exhausted { .. })),
        "{plain} {used}: {got:?}"
    );
}

/// Asked of every face of a part, one reader says what the single calls say for much less work.
#[test]
fn one_reader_for_all_faces_says_the_same_for_less() {
    let mut parts: Vec<(String, Brep)> = shapes().into_iter().map(|s| (s.name, s.body)).collect();
    parts.push(("holed".to_owned(), holed(20)));
    for (name, b) in &parts {
        for turned in [false, true] {
            let mut faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
            if turned {
                faces.reverse();
            }
            let (mut one, mut each) = (Budget::unlimited(), Budget::unlimited());
            let mut shapes = ChamferShapes::new(b);
            for f in faces {
                let got = shapes.shape(f, &mut one, &Stop::new()).unwrap();
                let alone = chamfer_shape(b, f, &mut each, &Stop::new()).unwrap();
                assert_eq!(got, alone, "{name}, {f:?}");
            }
            assert!(one.used() < each.used(), "{name}");
        }
    }
}

/// `b` with the strip's face on a net over the run 0 to 40 and the way from the top, at `d` from the corner, down to the side:
/// `off` moves the pole of a row and a column out of the plane by so much in `y` and in `z`.
fn strip_on_net(
    b: &Brep,
    strip: FaceId,
    d: f64,
    [along, across]: [&KnotVector; 2],
    off: impl Fn(usize, usize) -> f64,
) -> Brep {
    let mean = |k: &KnotVector, i: usize| {
        let p = k.degree();
        k.knots()[i + 1..=i + p].iter().sum::<f64>() / p as f64
    };
    let count = |k: &KnotVector| k.knots().len() - k.degree() - 1;
    let (n, m) = (count(along), count(across));
    // the net looks the way the plane did
    let Surface::Plane(was) = b.face(strip).unwrap().surface() else {
        panic!("a plane");
    };
    let turned = was.frame().z().as_vec().y < 0.0;
    let across = if turned {
        let knots = across.knots().iter().rev().map(|k| 1.0 - k).collect();
        KnotVector::new(across.degree(), knots).unwrap()
    } else {
        across.clone()
    };
    let mut net = Vec::new();
    for i in 0..n {
        for j in 0..m {
            let v = mean(&across, j);
            let y = d * if turned { v } else { 1.0 - v };
            let s = off(i, if turned { m - 1 - j } else { j });
            net.push([40.0 * mean(along, i), y - s, 20.0 - d + y + s]);
        }
    }
    let net = Net::new(n, m, net).unwrap();
    let net = NurbsSurface::new(along.clone(), across, net, None).unwrap();
    let mut draft = b.edit();
    draft.face_mut(strip).unwrap().surface = Surface::Nurbs(Arc::new(net));
    finished(draft, &[strip])
}

fn clamped(degree: usize, inner: &[f64]) -> KnotVector {
    let mut knots = vec![0.0; degree + 1];
    knots.extend(inner);
    knots.extend(vec![1.0; degree + 1]);
    KnotVector::new(degree, knots).unwrap()
}

/// The box with one edge cut by `d`, and its strip; then the same with every other face a spline.
fn cut_edge(d: f64) -> [(Brep, FaceId); 2] {
    let b = bevelled(d, d);
    let on = [20.0, 0.5 * d, 20.0 - 0.5 * d];
    let strip = face_at(&b, on);
    let net = scx_bodyq::nurbs_twin(&b, &[strip]).unwrap().body;
    let same = face_at(&net, on);
    [(b, strip), (net, same)]
}

/// A strip whose section bulges on a short piece of its way is none, wherever the piece lies: between the places that are
/// read as well as under one. A bulge that stays within what is allowed changes nothing. The bulge is `sqrt(2) s / 3` high at
/// most, 1 in 1000 of the width `sqrt(2) d` is allowed.
#[test]
fn a_bulge_between_the_places_is_no_chamfer() {
    let along = clamped(2, &[]);
    let (mut wrong, mut asked_for) = (Vec::new(), 0);
    let mut look = |name: String, b: &Brep, strip: FaceId, want: &str| {
        asked_for += 1;
        let other = b
            .faces()
            .map(scx_brep::Face::id)
            .find(|f| *f != strip)
            .unwrap();
        // one answer, whichever is asked first
        let _ = asked(b, [strip, other]);
        let got = short(&read(b, strip));
        if got != want {
            wrong.push(format!("{name}: {got}, not {want}"));
        }
    };
    for d in [0.3, 0.75, 1.5, 3.0, 5.0] {
        let equal = format!("{d:.4} {d:.4}");
        for (kind, (b, strip)) in ["exact", "spline"].into_iter().zip(cut_edge(d)) {
            // the inner knots of the part sent back, and the same ones in other places
            for shift in [-0.25, -0.1, 0.0, 0.1, 0.168, 0.3, 0.45, 0.6] {
                let inner = [0.300, 0.316, 0.332, 0.348, 0.364].map(|k| k + shift);
                let across = clamped(3, &inner);
                for s in [0.015, -0.015, 0.04, -0.04] {
                    let s = s * d / 1.5;
                    let bulge = |i: usize, j: usize| if (i, j) == (1, 4) { s } else { 0.0 };
                    let b = strip_on_net(&b, strip, d, [&along, &across], bulge);
                    look(format!("{kind} {d} {shift} {s}"), &b, strip, "other");
                }
                let small = |i: usize, j: usize| if (i, j) == (1, 4) { 1e-3 * d } else { 0.0 };
                let b = strip_on_net(&b, strip, d, [&along, &across], small);
                look(format!("{kind} {d} {shift} small"), &b, strip, &equal);
            }
            // in every span, the short ones and the long ones
            let across = clamped(3, &[0.2, 0.22, 0.24, 0.5, 0.52, 0.9]);
            for at in 1..9 {
                let bulge = |i: usize, j: usize| if (i, j) == (1, at) { 0.03 * d } else { 0.0 };
                let b = strip_on_net(&b, strip, d, [&along, &across], bulge);
                look(format!("{kind} {d} pole {at}"), &b, strip, "other");
            }
            // on a short piece of the run as well, between two of the sections that are read
            let run = clamped(2, &[0.345, 0.35, 0.355, 0.36]);
            let bulge = |i: usize, j: usize| if (i, j) == (3, 2) { 0.1 * d } else { 0.0 };
            let b = strip_on_net(&b, strip, d, [&run, &clamped(3, &[0.5])], bulge);
            look(format!("{kind} {d} short run"), &b, strip, "other");
        }
    }
    assert!(
        wrong.is_empty(),
        "{} of {asked_for}: {wrong:#?}",
        wrong.len()
    );
}

/// Chamfers written again on nets of any degree and knots, their poles off the plane by less than the resolution, stay
/// chamfers: none of them is uncertain.
#[test]
fn a_chamfer_written_on_any_net_is_one() {
    let mut seed = 0x9e37_79b9_u64;
    let mut next = move || {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (seed >> 11) as f64 / (1_u64 << 53) as f64
    };
    let (mut wrong, mut uncertain, mut all) = (Vec::new(), 0, 0);
    for d in [0.3, 0.75, 1.5, 3.0, 5.0] {
        let want = format!("{d:.4} {d:.4}");
        for (b, strip) in cut_edge(d) {
            for _ in 0..40 {
                let mut knots = || {
                    let degree = 1 + (4.0 * next()) as usize;
                    let mut inner: Vec<f64> = (0..(6.0 * next()) as usize)
                        .map(|_| 0.02 + 0.96 * next())
                        .collect();
                    inner.sort_by(f64::total_cmp);
                    clamped(degree, &inner)
                };
                let (along, across) = (knots(), knots());
                let last = |k: &KnotVector| k.knots().len() - k.degree() - 2;
                let (n, m) = (last(&along), last(&across));
                let size = 2e-6 * next();
                let off = |i: usize, j: usize| {
                    if i == 0 || j == 0 || i == n || j == m {
                        0.0
                    } else if (i + j).is_multiple_of(2) {
                        size
                    } else {
                        -size
                    }
                };
                let b = strip_on_net(&b, strip, d, [&along, &across], off);
                let got = short(&read(&b, strip));
                all += 1;
                uncertain += usize::from(got == "uncertain");
                if got != want {
                    wrong.push(format!("{d}: {got}"));
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{uncertain} uncertain of {all}: {wrong:#?}"
    );
}

/// Slots that leave 2.8 of the top between the places that are read, on more than half of the run: never a chamfer of 1.5,
/// though every place reads a wide top. With slots on less than half it stays one.
#[test]
fn slots_between_the_places_are_met() {
    for (half, want) in [(0.7, false), (0.3, true)] {
        let mut b = bevelled(1.5, 1.5);
        for k in 0..15 {
            let middle = 2.5 * f64::from(k + 1);
            let slot = block([middle - half, 2.8, 15.0], [2.0 * half, 4.0, 10.0]);
            b = cut(&b, &slot);
        }
        let got = short(&read(&b, face_at(&b, [20.0, 0.75, 19.25])));
        assert_eq!(got == EQUAL, want, "{half}: {got}");
    }
}

/// A strip whose edge on the top runs out by 0.05 on a fiftieth of the run, between two places that are read, has no
/// constant setback, and is no chamfer.
#[test]
fn an_edge_that_swings_out_between_the_places_is_no_chamfer() {
    let b = bevelled(1.5, 1.5);
    let strip = face_at(&b, [20.0, 0.75, 19.25]);
    let top = face_at(&b, [20.0, 15.0, 20.0]);
    for at in [0.3, 0.41, 0.5, 0.77] {
        let knots = clamped(2, &[at, at + 0.004, at + 0.008, at + 0.012]);
        let off = |i: usize| if i == 3 { 0.05 } else { 0.0 };
        let mean = |i: usize| 0.5 * (knots.knots()[i + 1] + knots.knots()[i + 2]);
        let out = |i: usize| [40.0 * mean(i), 1.5 + off(i), 20.0];
        let low = |i: usize| [40.0 * mean(i), 0.0, 18.5];
        let Surface::Plane(was) = b.face(strip).unwrap().surface() else {
            panic!("a plane");
        };
        let turned = was.frame().z().as_vec().y < 0.0;
        let net = (0..7).flat_map(|i| {
            if turned {
                [low(i), out(i)]
            } else {
                [out(i), low(i)]
            }
        });
        let net = Net::new(7, 2, net.collect()).unwrap();
        let net = NurbsSurface::new(knots.clone(), clamped(1, &[]), net, None).unwrap();
        let mut draft = b.edit();
        draft.face_mut(strip).unwrap().surface = Surface::Nurbs(Arc::new(net));
        let e = between(&b, strip, top);
        let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
            panic!("a curve");
        };
        let back = curve.point(interval.min()).x > 20.0;
        let curve = NurbsCurve::new(knots.clone(), (0..7).map(out).collect(), None).unwrap();
        let curve = if back { curve.reversed() } else { curve };
        let interval = curve.domain();
        draft.edge_mut(e).unwrap().shape = EdgeShape::Curve {
            interval,
            curve: Curve::Nurbs(Arc::new(curve)),
        };
        let b = finished(draft, &[strip, top]);
        let got = short(&read(&b, strip));
        assert!(got == "uncertain" || got == "other", "{at}: {got}");
    }
}

/// `b`, the box with its edge at `y = 0` cut by `d`, its top on a net that rises by about 0.01 about its middle and not at its
/// edges. It is no analytic surface, so no motion carries it and the side into themselves.
fn waved_top(b: &Brep, d: f64) -> Brep {
    let top = face_at(b, [20.0, 15.0, 20.0]);
    let Surface::Plane(was) = b.face(top).unwrap().surface() else {
        panic!("a plane");
    };
    let up = was.frame().z().as_vec().z > 0.0;
    let mut net = Vec::new();
    for i in 0..5 {
        for j in 0..5 {
            let (u, v) = (f64::from(i) / 4.0, f64::from(j) / 4.0);
            let x = 40.0 * if up { u } else { 1.0 - u };
            let z = if (i, j) == (2, 3) { 20.07 } else { 20.0 };
            net.push([x, d + (30.0 - d) * v, z]);
        }
    }
    let bezier = clamped(4, &[]);
    let net =
        NurbsSurface::new(bezier.clone(), bezier, Net::new(5, 5, net).unwrap(), None).unwrap();
    let mut draft = b.edit();
    draft.face_mut(top).unwrap().surface = Surface::Nurbs(Arc::new(net));
    finished(draft, &[top])
}

fn sampled(got: &StripShape) -> Option<bool> {
    match got {
        StripShape::Chamfer(c) => Some(c.sampled),
        _ => None,
    }
}

/// Where one motion carries both faces into themselves the answer is proved, and elsewhere it is read and says so. There a
/// bulge of the strip's section under one of the seven places across is found, and one that lies wholly between two of them
/// is not, however high. With a motion both are.
#[test]
fn a_read_answer_says_so_and_a_proved_one_misses_no_bulge() {
    for d in [0.3, 1.5, 5.0] {
        // the waved top is carried on with its bend, so a setback on it is off by some 1e-4 of itself
        let is_one = |got: &StripShape| match got {
            StripShape::Chamfer(c) => c
                .sides
                .iter()
                .all(|s| (s.setback.mm() - d).abs() <= 1e-3 * d),
            _ => false,
        };
        let b = bevelled(d, d);
        let strip = face_at(&b, [20.0, 0.5 * d, 20.0 - 0.5 * d]);
        let waved = waved_top(&b, d);
        for (b, read_only) in [(&b, false), (&waved, true)] {
            let got = read(b, strip);
            assert!(is_one(&got), "{d}, {read_only}: {got:?}");
            assert_eq!(sampled(&got), Some(read_only), "{d}");
            let along = clamped(2, &[]);
            for (from, missed) in [(0.27, true), (0.40, false)] {
                let inner = [0.0, 0.025, 0.05, 0.075, 0.1].map(|k| from + k);
                let bulge = |i: usize, j: usize| if (i, j) == (1, 4) { 0.3 * d } else { 0.0 };
                let b = strip_on_net(b, strip, d, [&along, &clamped(3, &inner)], bulge);
                let got = read(&b, strip);
                if missed && read_only {
                    assert!(is_one(&got), "{d}, {from}: {got:?}");
                } else {
                    assert_eq!(short(&got), "other", "{d}, {from}, {read_only}");
                }
                assert_ne!(sampled(&got), Some(false), "{d}, {from}");
            }
        }
    }
}

/// The look for what lies between the places is paid for too: a grant of what it takes is enough, one less is not, and a
/// stop comes out as one. Twice the nets' pieces take no more than some twice the work.
#[test]
fn what_lies_between_the_places_is_paid_for() {
    let [(b, strip), _] = cut_edge(1.5);
    let with = |n: u32| {
        let inner: Vec<f64> = (1..n).map(|k| f64::from(k) / f64::from(n)).collect();
        let net = clamped(3, &inner);
        strip_on_net(&b, strip, 1.5, [&net, &clamped(3, &[0.3, 0.6])], |_, _| 0.0)
    };
    let look = |b: &Brep, grant: u64, stop: &Stop| {
        let mut budget = Budget::new(grant);
        let got = chamfer_shape(b, strip, &mut budget, stop);
        (got, budget.used())
    };
    let stop = Stop::new();
    let (got, used) = look(&with(40), u64::MAX, &stop);
    assert_eq!(short(&got.unwrap()), EQUAL);
    let (got, more) = look(&with(80), u64::MAX, &stop);
    assert_eq!(short(&got.unwrap()), EQUAL);
    assert!(more > used && more < 3 * used, "{used} {more}");
    assert!(look(&with(40), used, &stop).0.is_ok());
    for grant in [used - 1, used - 100, used / 2] {
        let (got, _) = look(&with(40), grant, &stop);
        assert!(
            matches!(got, Err(BodyqError::Exhausted { .. })),
            "{grant}: {got:?}"
        );
    }
    stop.set();
    assert!(matches!(
        look(&with(40), u64::MAX, &stop).0,
        Err(BodyqError::Cancelled)
    ));
}
