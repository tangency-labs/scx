// Written for solidcorex. Apache-2.0.
//! Row `PF13486` (#4184, ruling D216): which strips have the shape of a chamfer.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{Chamfer, Size};
use scx_bodyq::{BodyqError, StripShape, Unclear, chamfer_shape};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Corner, Region};
use scx_surface::blend::Section;
use scx_taper::{Span, Taper};

use crate::sc_b11::{
    at, blended, block, chamfer, circle, cut, cylinder, edges_at, extrude_in, face_at, fillet,
    frame, mm, polygon, with_cx,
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
    let slot = block([-1.0, 5.0, 15.0], [50.0, 4.0, 10.0]);
    let s = shape("box 1.5, slot along", cut(&b15, &slot), [5.0, 0.75, 19.25]);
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
    for d in [3.0, 5.0, 5.2, 5.3, 6.0, 8.0, 8.3, 10.0, 15.0] {
        let name = format!("slope {d} x {d}");
        all.push(shape(
            &name,
            bevelled(d, d),
            [20.0, 0.5 * d, 20.0 - 0.5 * d],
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
        all.push(shape(&name, plate, [20.0, 0.5 * d, 3.0 - 0.5 * d]));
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
        StripShape::Unclear(Unclear::Pairs(_)) => "pairs".to_owned(),
        StripShape::Unclear(Unclear::SideBySide(_)) => "side by side".to_owned(),
        StripShape::Unclear(Unclear::Wide(_)) => "wide".to_owned(),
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

/// The answer for every shape, worked out by hand from the sizes drawn. The strip's width is 1.41421 `d`
/// for equal setbacks `d` at a right angle, and it is a chamfer up to half of the narrower face.
fn expected(name: &str) -> String {
    match name {
        "box 1x2" => "1.0000 2.0000".to_owned(),
        // the land beside the slot is 3.5 wide, the strip 2.12
        "box 1.5, slot along" => "wide".to_owned(),
        n if n.starts_with("two alike") || n.starts_with("small beside wide") => {
            "side by side".to_owned()
        }
        // the side is 20 - d wide: half of it is reached at 20 / (1 + 2.82843) = 5.224, all of it at 8.284
        "slope 3 x 3" => "3.0000 3.0000".to_owned(),
        "slope 5 x 5" => "5.0000 5.0000".to_owned(),
        "slope 5.2 x 5.2" => "5.2000 5.2000".to_owned(),
        "slope 5.3 x 5.3" | "slope 6 x 6" | "slope 8 x 8" => "wide".to_owned(),
        n if n.starts_with("slope") => "other".to_owned(),
        // the edge of the plate is 3 - 2 d wide: half of it is reached at 3 / 4.82843 = 0.621
        "plate 3, 0.3 twice" => "0.3000 0.3000".to_owned(),
        "plate 3, 0.6 twice" => "0.6000 0.6000".to_owned(),
        // all of it at 3 / 3.41421 = 0.879
        "plate 3, 0.8 twice" => "wide".to_owned(),
        "plate 3, 1 twice" => "other".to_owned(),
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

/// All round the foot of a box with rounded uprights, its walls upright or leaning: each piece of the
/// chamfer is known, the ones round the uprights too, and nothing else of the box is.
#[test]
fn every_piece_of_a_chain_is_known() {
    for lean in [0.0, 4.0, -4.0] {
        let b = tapered(lean, true);
        for b in [scx_bodyq::nurbs_twin(&b, &[]).unwrap().body, b] {
            for f in b.faces() {
                let low = f.uses().all(|u| u.edge().start().point().z < 2.0);
                let flat = f.uses().all(|u| u.edge().start().point().z.abs() < 1e-6);
                let got = short(&read(&b, f.id()));
                if low && !flat {
                    let d: Vec<f64> = got.split(' ').filter_map(|x| x.parse().ok()).collect();
                    let near = d.len() == 2 && d.iter().all(|d| (d - 1.5).abs() < 1e-3);
                    assert!(near, "{lean}, {:?}: {got}", f.id());
                } else {
                    assert_eq!(got, "other", "{lean}, {:?}", f.id());
                }
            }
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
        // Beside the bore, `a` from x, the top is 20 / cos a - 5.5 wide to its end at x and 15 / sin a - 5.5
        // to its side: below 14.5368 on half of the turn. Across the rod it is 37.
        let want = if bore { [14.5368, 18.5] } else { [18.5, 37.0] };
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
