// Written for solidcorex. Apache-2.0.
//! Row `PF13504`: a blend that ends flat in the plane of a notch's ceiling or floor, where the notch
//! ends within the blend's section. The notch's flat face goes back to the blend's edge, round the
//! notch's inner corner, and the blend's own end covers only what the notch left.
//!
//! The block is 20 x 10 x 10, its end cut by the upright plane through (18, 0) and (23, 10). The notch
//! is 4 long and runs into the upright corner edge at (18, 0), square to the face it is cut in, so a
//! sliver of the corner stands beside it and the edge goes on past it.
#![allow(clippy::unwrap_used, reason = "a failed fixture fails the test")]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::relations::{Map, moved};

use crate::sc::{
    arc, area, block, cut, edge_at, edges_at, extrude_xy, line, mm, polygon, sound, vol,
};

/// The face the notch is cut in.
#[derive(Debug, Clone, Copy, PartialEq)]
enum In {
    Front,
    End,
}

/// The block with a notch `deep` in the face `side`, from `z[0]` to `z[1]`.
fn notched(side: In, deep: f64, z: [f64; 2]) -> Brep {
    let b = cut(
        &block([0.0; 3], [20.0, 10.0, 10.0]),
        &extrude_xy(
            polygon(&[[17.5, -1.0], [30.0, -1.0], [30.0, 11.0], [23.5, 11.0]]),
            vec![],
            -1.0,
            11.0,
        ),
    );
    // along the face from the corner edge, and into the part square to it
    let l = 5.0_f64.sqrt();
    let (t, n) = match side {
        In::Front => ([-1.0, 0.0], [0.0, 1.0]),
        In::End => ([1.0 / l, 2.0 / l], [-2.0 / l, 1.0 / l]),
    };
    let at = |a: f64, b: f64| [18.0 + a * t[0] + b * n[0], a * t[1] + b * n[1]];
    let mut p = vec![at(0.0, -1.5), at(4.0, -1.5), at(4.0, deep), at(0.0, deep)];
    if side == In::Front {
        p.reverse();
    }
    cut(&b, &extrude_xy(polygon(&p), vec![], z[0], z[1]))
}

/// What a blend of size `d` takes from the section square to the edge, how long its own line is there,
/// how far it goes along each face, and how much of its section a notch `deep` holds.
fn section(round: bool, d: f64, deep: f64) -> [f64; 4] {
    // the angle inside the part, 116.565 degrees
    let turn = PI - fmath::atan2(2.0, 1.0);
    if round {
        let s = d / fmath::tan(turn / 2.0);
        // up from the face to where the arc is over the edge
        let y = deep.min(d - (d * d - s * s).sqrt());
        let part = |u: f64| 0.5 * (u * (d * d - u * u).sqrt() + d * d * fmath::asin(u / d));
        [
            d * s - d * d * (PI - turn) / 2.0,
            d * (PI - turn),
            s,
            s * y - (part(d) - part(d - y)),
        ]
    } else {
        // the chord is over the edge this far up
        let y = d * fmath::tan((PI - turn) / 2.0);
        let past = ((y - deep) / y).max(0.0);
        [
            d * d * fmath::sin(turn) / 2.0,
            2.0 * d * fmath::sin(turn / 2.0),
            d,
            d * y / 2.0 * (1.0 - past * past),
        ]
    }
}

fn blended(
    b: &Brep,
    z: &[f64],
    (round, d): (bool, f64),
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let picks: Vec<[f64; 3]> = z.iter().map(|&z| [18.0, 0.0, z]).collect();
    let ask = BlendAsk {
        edges: edges_at(b, &picks),
        size: if round {
            Size::Radius(mm(d))
        } else {
            Size::Chamfer(Chamfer::Equal(mm(d)))
        },
        section: if round {
            Section::Circle
        } else {
            Section::Chord
        },
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], &BlendOptions::default(), &mut cx).map(|d| d.done.body)
}

/// Every edge piece at `z` blended by `how`, `h` long in all with `ends` flat ends at the notch: sound,
/// and the volume and area by hand.
fn right(what: &str, b: &Brep, z: &[f64], (h, ends): (f64, f64), how: (bool, f64), deep: f64) {
    let [taken, line, along, held] = section(how.0, how.1, deep);
    let gained = h * (line - 2.0 * along) - 2.0 * held * ends;
    // the area of a round's spline copy is measured to some 2e-7
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let case = format!("{what}, round {} {}, {proofs:?}", how.0, how.1);
        let made = blended(b, z, how, proofs);
        assert!(made.is_ok(), "{case}: {made:?}");
        let made = made.unwrap();
        sound(&case, &made);
        let v = vol(b) - vol(&made) - taken * h;
        let a = area(&made) - area(b) - gained;
        assert!(
            v.abs() < 1e-7 && a.abs() < 1e-6,
            "{case}: volume {v:e}, area {a:e}"
        );
    }
}

/// The size of the chamfer whose line runs through the inner corner of a notch 0.5 deep.
fn through_corner() -> f64 {
    0.5 / fmath::tan(fmath::atan2(2.0, 1.0) / 2.0)
}

/// Sizes that end before the notch's back, on its inner corner, past it, and at its far end.
#[test]
fn a_blend_ends_round_a_notch_no_deeper_than_it_reaches() {
    let sizes = [
        (false, 0.5),
        // the notch's inner corner outside the triangle cut off, on its line, inside it
        (false, 0.8),
        (false, through_corner()),
        (false, 0.81),
        (false, 1.0),
        (false, 2.0),
        (false, 4.0),
        (true, 1.0),
        (true, 4.0),
    ];
    for side in [In::Front, In::End] {
        let b = notched(side, 0.5, [7.0, 8.5]);
        for how in sizes {
            right(
                &format!("{side:?}, above"),
                &b,
                &[9.0],
                (1.5, 1.0),
                how,
                0.5,
            );
            right(
                &format!("{side:?}, below"),
                &b,
                &[3.0],
                (7.0, 1.0),
                how,
                0.5,
            );
        }
        for how in [(false, 2.0), (true, 4.0)] {
            right(
                &format!("{side:?}, both"),
                &b,
                &[3.0, 9.0],
                (8.5, 2.0),
                how,
                0.5,
            );
        }
    }
}

#[test]
fn a_notch_of_another_depth_or_at_an_end_of_the_edge_is_the_same() {
    for deep in [0.3, 1.5] {
        for how in [(false, 1.0), (false, 3.5), (true, 6.0)] {
            let low = notched(In::Front, deep, [-1.0, 5.0]);
            right(
                &format!("{deep} deep, at the bottom"),
                &low,
                &[8.0],
                (5.0, 1.0),
                how,
                deep,
            );
            let high = notched(In::End, deep, [5.0, 11.0]);
            right(
                &format!("{deep} deep, at the top"),
                &high,
                &[2.0],
                (5.0, 1.0),
                how,
                deep,
            );
        }
    }
}

#[test]
fn a_spline_copy_ends_as_the_part_itself() {
    for side in [In::Front, In::End] {
        let b = scx_bodyq::nurbs_twin(&notched(side, 0.5, [7.0, 8.5]), &[])
            .unwrap()
            .body;
        for how in [(false, through_corner()), (false, 2.0), (true, 4.0)] {
            right(
                &format!("{side:?}, spline copy"),
                &b,
                &[9.0],
                (1.5, 1.0),
                how,
                0.5,
            );
        }
    }
}

/// What a step more or a rounded corner in the notch's back leaves is cut out as well.
#[test]
fn a_notch_with_a_stepped_or_rounded_back_is_cut_out_whole() {
    let plain = notched(In::Front, 0.5, [20.0, 21.0]);
    let stepped = polygon(&[
        [14.0, -1.0],
        [18.0, -1.0],
        [18.0, 0.3],
        [17.2, 0.3],
        [17.2, 0.7],
        [14.0, 0.7],
    ]);
    let rounded = vec![
        line([14.0, -1.0], [18.0, -1.0]),
        line([18.0, -1.0], [18.0, 0.2]),
        arc([17.7, 0.2], 0.3, 0.0, PI / 2.0),
        line([17.7, 0.5], [14.0, 0.5]),
        line([14.0, 0.5], [14.0, -1.0]),
    ];
    // what each holds of the section of a chamfer of 2: at the height `y` its line stands `x(y)` back
    // from the edge
    let x = |y: f64| 2.0 - y * (1.0 + 5.0_f64.sqrt()) / 2.0;
    let to = |lo: f64, hi: f64| (hi - lo) * (x(lo) + x(hi)) / 2.0;
    let step = to(0.0, 0.7) - 0.4 * 0.8;
    let bend = to(0.0, 0.5) - 0.3 * 0.3 * (1.0 - PI / 4.0);
    for (name, outline, held) in [("stepped", stepped, step), ("rounded", rounded, bend)] {
        let b = cut(&plain, &extrude_xy(outline, vec![], 7.0, 8.5));
        for (z, h) in [(9.0, 1.5), (3.0, 7.0)] {
            let made = blended(&b, &[z], (false, 2.0), Proofs::Prove).unwrap();
            sound(name, &made);
            let [taken, line, along, _] = section(false, 2.0, 0.5);
            let v = vol(&b) - vol(&made) - taken * h;
            let a = area(&made) - area(&b) - (h * (line - 2.0 * along) - 2.0 * held);
            assert!(
                v.abs() < 1e-7 && a.abs() < 1e-7,
                "{name} at {z}: {v:e}, {a:e}"
            );
        }
    }
}

/// The same edge seen from the other side, a hollow the shape of the notched block: the blend fills.
#[test]
fn a_fill_in_a_hollow_of_the_same_shape_is_cut_out_too() {
    let hollow = cut(
        &block([-3.0; 3], [30.0, 20.0, 20.0]),
        &notched(In::Front, 0.5, [7.0, 8.5]),
    );
    for how in [(false, 2.0), (true, 4.0)] {
        let made = blended(&hollow, &[9.0], how, Proofs::Prove).unwrap();
        sound("hollow", &made);
        let [taken, line, along, held] = section(how.0, how.1, 0.5);
        let v = vol(&made) - vol(&hollow) - taken * 1.5;
        let a = area(&made) - area(&hollow) - (1.5 * (line - 2.0 * along) - 2.0 * held);
        assert!(v.abs() < 1e-7 && a.abs() < 1e-7, "{how:?}: {v:e}, {a:e}");
    }
}

/// A second notch in the slanted end, its ceiling at the same height and within the blend's section: not
/// cut out, so refused; one lower down is no matter to the piece above.
#[test]
fn a_second_notch_of_the_same_height_is_refused_by_name() {
    let l = 5.0_f64.sqrt();
    let at = |a: f64, b: f64| [18.0 + (a - 2.0 * b) / l, (2.0 * a + b) / l];
    let second = |z: [f64; 2]| {
        let p = [at(0.8, -1.5), at(2.0, -1.5), at(2.0, 0.5), at(0.8, 0.5)];
        let b = notched(In::Front, 0.3, [7.0, 8.5]);
        cut(&b, &extrude_xy(polygon(&p), vec![], z[0], z[1]))
    };
    let level = second([7.0, 8.5]);
    for (z, how) in [(9.0, (false, 2.0)), (3.0, (false, 3.0)), (9.0, (true, 5.0))] {
        let e = blended(&level, &[z], how, Proofs::Sample)
            .map(|_| ())
            .unwrap_err();
        assert!(
            matches!(e, InsertError::EndFaceCrossed { .. }),
            "{z} {how:?}: {e:?}"
        );
    }
    // its spline copy is no other
    let copy = scx_bodyq::nurbs_twin(&level, &[]).unwrap().body;
    let e = blended(&copy, &[9.0], (false, 2.0), Proofs::Sample).map(|_| ());
    assert!(
        matches!(e, Err(InsertError::EndFaceCrossed { .. })),
        "{e:?}"
    );
    // a little lower it is no matter, also where the part leans and the box about its end is thick
    let lower = second([6.0, 8.4]);
    right("a lower one", &lower, &[9.0], (1.5, 1.0), (false, 2.0), 0.3);
    let lean = Affine::rotation(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0), 0.7).unwrap();
    let map = Map {
        name: "leaning",
        affine: lean,
        scale: 1.0,
    };
    let turned = moved(&lower, &map).unwrap();
    let pick = lean.apply(Point3::new(18.0, 0.0, 9.0));
    let how = Size::Chamfer(Chamfer::Equal(mm(2.0)));
    let edge = [edge_at(&turned, [pick.x, pick.y, pick.z])];
    let made = crate::sc::blended(&turned, &edge, how, Section::Chord).unwrap();
    sound("leaning", &made);
    let v = vol(&turned) - vol(&made) - 1.5 * section(false, 2.0, 0.3)[0];
    assert!(v.abs() < 1e-7, "leaning: {v:e}");
}

/// The blend's work under a grant of `limit`, `stopped` before it starts or not.
fn work(b: &Brep, limit: u64, stopped: bool) -> Result<u64, InsertError> {
    let ask = BlendAsk {
        edges: edges_at(b, &[[18.0, 0.0, 9.0]]),
        size: Size::Chamfer(Chamfer::Equal(mm(2.0))),
        section: Section::Chord,
    };
    let doc = Document::default();
    let settings = Settings::new().with_budget(limit);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    if stopped {
        stop.set();
    }
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_blend::blend_step(b, &[ask], &BlendOptions::default(), &mut cx).map(|d| d.done.report.work)
}

#[test]
fn a_short_grant_and_a_stop_come_out_as_themselves() {
    let b = notched(In::Front, 0.5, [7.0, 8.5]);
    let full = work(&b, 10_000_000_000, false).unwrap();
    for k in 0..40 {
        let e = work(&b, full * k / 40, false).unwrap_err();
        assert_eq!(
            e.kind(),
            ErrorKind::Exhausted,
            "{k} fortieths of {full}: {e:?}"
        );
    }
    let e = work(&b, 10_000_000_000, true).unwrap_err();
    assert!(matches!(e, InsertError::Stopped), "{e:?}");
    // the whole work is enough, and one unit less is not. (Not on a spline copy: the full check's finer
    // proofs along its edges take a share of what is left, and do less on a shorter grant)
    for (name, b) in [
        ("plain", b),
        ("10 steps", toothed(10)),
        ("40 steps", toothed(40)),
        ("160 steps", toothed(160)),
    ] {
        let full = work(&b, 10_000_000_000, false).unwrap();
        assert_eq!(work(&b, full, false).unwrap(), full, "{name}");
        let e = work(&b, full - 1, false).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{name}: {e:?}");
    }
}

/// The block with a notch whose back is a row of `n` steps, all within the blend.
fn toothed(n: u32) -> Brep {
    let mut p = vec![[14.0, -1.0], [18.0, -1.0], [18.0, 0.2]];
    for k in 0..n {
        let x = 18.0 - 0.8 * f64::from(k) / f64::from(n);
        let half = 0.4 / f64::from(n);
        p.extend([[x - half, 0.2], [x - half, 0.3], [x - 2.0 * half, 0.3]]);
        p.push([x - 2.0 * half, 0.2]);
    }
    p.push([14.0, 0.2]);
    let plain = notched(In::Front, 0.5, [20.0, 21.0]);
    cut(&plain, &extrude_xy(polygon(&p), vec![], 7.0, 8.5))
}

/// A notch whose back is a row of steps: four times the steps, no more than
/// about four times the work.
#[test]
fn the_work_grows_with_the_notch_s_outline() {
    let [few, many] = [10, 40].map(|n| work(&toothed(n), 10_000_000_000, false).unwrap());
    assert!(many < 5 * few, "{few} for 10 steps, {many} for 40");
}
