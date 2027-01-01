// Written for solidcorex. Apache-2.0.
//! Row `PF13486` (#4184, ruling D216): which strips have the shape of a chamfer.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{Chamfer, Size};
use scx_bodyq::{StripShape, chamfer_shape};
use scx_brep::{Brep, Document, FaceId};
use scx_local::Motion;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_planar::{Corner, Region};
use scx_surface::blend::Section;
use scx_taper::{Span, Taper};

use crate::sc_b11::{
    at, blended, block, chamfer, cut, cylinder, edges_at, extrude_in, face_at, fillet, frame, mm,
    polygon, vol, with_cx,
};

struct Shape {
    name: String,
    body: Brep,
    strip: [f64; 3],
    /// Points on the faces moved together, and their outward direction.
    moved: Vec<[f64; 3]>,
    out: [f64; 3],
}

fn shape(name: &str, body: Brep, strip: [f64; 3], top: [f64; 3], up: f64) -> Shape {
    Shape {
        name: name.to_owned(),
        body,
        strip,
        moved: vec![top],
        out: [0.0, 0.0, up],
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
    let top = [33.0, 21.0, 20.0];
    let b15 = chamfer(&boxed(), &[edge], 1.5);
    all.push(shape("box 1.5", b15.clone(), [20.0, 0.75, 19.25], top, 1.0));
    all.push(shape(
        "box 1.5 drawn",
        bevelled(1.5, 1.5),
        [20.0, 0.75, 19.25],
        top,
        1.0,
    ));
    let b = boxed();
    let size = Size::Chamfer(Chamfer::Distances {
        first: mm(1.0),
        second: mm(2.0),
        along: face_at(&b, [20.0, 15.0, 20.0]),
    });
    let b = blended(&b, edges_at(&b, &[edge]), size, Section::Chord);
    all.push(shape("box 1x2", b, [20.0, 0.5, 19.0], top, 1.0));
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
        let foot = [0.0, 0.0, 0.0];
        let y = -30.0 + s;
        all.push(shape(name, b.clone(), [0.0, y, c], foot, -1.0));
        if round {
            // the strip round an upright: the one face met by the first strip that is no wall
            let first = face_at(&b, [0.0, y, c]);
            let corner = b
                .face(first)
                .unwrap()
                .uses()
                .flat_map(|u| u.edge().fins())
                .map(|n| n.face)
                .find(|&f| {
                    f != first
                        && f != face_at(&b, foot)
                        && b.face(f)
                            .unwrap()
                            .uses()
                            .all(|u| u.edge().start().point().z < 2.0)
                });
            if let Some(f) = corner {
                let e = b.face(f).unwrap().uses().next().unwrap().edge().id();
                println!("{name}: corner piece {f:?} {e:?}: {}", read(&b, f));
            } else {
                println!("{name}: no corner piece found");
            }
        }
    }
    let rod = cylinder([0.0; 3], [0.0, 0.0, 1.0], 20.0, 30.0);
    let rod = chamfer(&rod, &[[20.0, 0.0, 30.0]], 1.5);
    all.push(shape(
        "rod rim",
        rod,
        [0.0, 19.25, 29.25],
        [1.0, 2.0, 30.0],
        1.0,
    ));
    let cone = with_cx(|cx| {
        scx_make::cone(&at([0.0; 3]), [mm(20.0), mm(10.0)], mm(30.0), cx)
            .unwrap()
            .body
    });
    let cone = chamfer(&cone, &[[10.0, 0.0, 30.0]], 1.5);
    let (sin, cos) = (1.0 / 10f64.sqrt(), 3.0 / 10f64.sqrt());
    let mid = [0.0, 10.0 - 0.75 + 0.75 * sin, 30.0 - 0.75 * cos];
    all.push(shape("cone rim", cone, mid, [1.0, 2.0, 30.0], 1.0));
    let bored = cut(
        &boxed(),
        &cylinder([20.0, 15.0, -1.0], [0.0, 0.0, 1.0], 4.0, 30.0),
    );
    let bored = chamfer(&bored, &[[24.0, 15.0, 20.0]], 1.5);
    all.push(shape("bore rim", bored, [20.0, 19.75, 19.25], top, 1.0));
    let hole = cylinder([20.0, 0.0, -1.0], [0.0, 0.0, 1.0], 3.0, 30.0);
    all.push(shape(
        "box 1.5, hole",
        cut(&b15, &hole),
        [5.0, 0.75, 19.25],
        top,
        1.0,
    ));
    let small = cylinder([20.0, 0.75, -1.0], [0.0, 0.0, 1.0], 0.3, 30.0);
    all.push(shape(
        "box 1.5, hole inside",
        cut(&b15, &small),
        [5.0, 0.75, 19.25],
        top,
        1.0,
    ));
    let slot = block([18.0, -1.0, 15.0], [4.0, 40.0, 10.0]);
    let mut s = shape(
        "box 1.5, slot",
        cut(&b15, &slot),
        [5.0, 0.75, 19.25],
        [5.0, 20.0, 20.0],
        1.0,
    );
    s.moved.push([35.0, 20.0, 20.0]);
    all.push(s);
    let slot = block([-1.0, 5.0, 15.0], [50.0, 4.0, 10.0]);
    let mut s = shape(
        "box 1.5, slot along",
        cut(&b15, &slot),
        [5.0, 0.75, 19.25],
        [5.0, 3.0, 20.0],
        1.0,
    );
    s.moved.push([5.0, 20.0, 20.0]);
    all.push(s);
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
    let mut s = shape(
        "box 1.5, split",
        split,
        [20.0, 0.75, 19.25],
        [20.0, 2.0, 20.0],
        1.0,
    );
    s.moved.push([20.0, 3.0, 20.0]);
    s.moved.push([20.0, 15.0, 20.0]);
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
    all.push(shape(
        "two alike, upper",
        two.clone(),
        [20.0, 2.0, 19.5],
        top,
        1.0,
    ));
    all.push(shape("two alike, lower", two, [20.0, 0.5, 18.0], top, 1.0));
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
        top,
        1.0,
    ));
    all.push(shape(
        "small beside wide, wide",
        uneven,
        [20.0, 1.75, 17.35],
        top,
        1.0,
    ));
    for d in [3.0, 5.0, 5.2, 5.3, 6.0, 8.0, 8.3, 10.0, 15.0] {
        let name = format!("slope {d} x {d}");
        all.push(shape(
            &name,
            bevelled(d, d),
            [20.0, 0.5 * d, 20.0 - 0.5 * d],
            top,
            1.0,
        ));
    }
    // a plate 3 thick, both edges cut
    for d in [0.3, 0.6, 0.8, 1.0] {
        let plate = along_x(&[
            [d, 3.0],
            [0.0, 3.0 - d],
            [0.0, d],
            [d, 0.0],
            [30.0, 0.0],
            [30.0, 3.0],
        ]);
        let name = format!("plate 3, {d} twice");
        all.push(shape(
            &name,
            plate,
            [20.0, 0.5 * d, 3.0 - 0.5 * d],
            [33.0, 21.0, 3.0],
            1.0,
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
    all.push(shape(
        "inside corner 1.5",
        inside,
        [20.0, 10.75, 5.75],
        [20.0, 20.0, 5.0],
        1.0,
    ));
    // a strip drawn across at a slant: 1 at one end, 2 at the other
    all
}

fn read(b: &Brep, f: FaceId) -> String {
    let mut budget = Budget::new(10_000_000);
    let got = chamfer_shape(b, f, &mut budget, &Stop::new());
    let used = budget.used();
    match got {
        Ok(StripShape::Chamfer(c)) => {
            let [p, q] = &c.sides;
            format!(
                "Chamfer {:.6} on {:.3}, {:.6} on {:.3}, width {:.6}, sampled {}, work {used}",
                p.setback.mm(),
                p.width.mm(),
                q.setback.mm(),
                q.width.mm(),
                c.width.mm(),
                c.sampled,
            )
        }
        other => format!("{other:?}, work {used}"),
    }
}

fn volumes(s: &Shape) -> String {
    let faces: Vec<FaceId> = s.moved.iter().map(|&p| face_at(&s.body, p)).collect();
    let v = Vec3::new(s.out[0], s.out[1], s.out[2]);
    let mut out = format!("{:.4}", vol(&s.body));
    for by in [1.0, -1.0] {
        let m = Motion::Translate(v * by);
        let short = |e: String| e.chars().take(60).collect::<String>();
        let local = with_cx(|cx| scx_local::move_faces(&s.body, &faces, m, cx)).map_or_else(
            |e| short(format!("{e:?}")),
            |d| format!("{:.4}", vol(&d.body)),
        );
        let direct = with_cx(|cx| scx_offset::direct::move_faces(&s.body, &faces, m, cx))
            .map_or_else(
                |e| short(format!("{e:?}")),
                |d| format!("{:.4}", vol(&d.body)),
            );
        let asks: Vec<_> = faces.iter().map(|&f| (f, mm(by))).collect();
        let offset = with_cx(|cx| offset_faces(&s.body, &asks, Join::Extend, cx)).map_or_else(
            |e| short(format!("{e:?}")),
            |d| format!("{:.4}", vol(&d.body)),
        );
        out += &format!(" | {by}: local {local} ; direct {direct} ; offset {offset}");
    }
    out
}

fn put(b: &Brep, a: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(a, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

#[test]
fn the_table_of_shapes() {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.83).unwrap();
    let away = Affine::translation(Vec3::new(7000.0, -3000.0, 9000.0));
    for s in shapes() {
        let f = face_at(&s.body, s.strip);
        println!("## {}", s.name);
        println!("exact : {}", read(&s.body, f));
        let net = scx_bodyq::nurbs_twin(&s.body, &[]).unwrap().body;
        println!("spline: {}", read(&net, face_at(&net, s.strip)));
        let far = put(&put(&net, &turn), &away);
        let p = s.strip;
        let q = away.apply(turn.apply(Point3::new(p[0], p[1], p[2])));
        println!("far   : {}", read(&far, face_at(&far, [q.x, q.y, q.z])));
        println!("moves : {}", volumes(&s));
    }
}
