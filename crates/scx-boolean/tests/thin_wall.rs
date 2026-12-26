// Written for solidcorex. Apache-2.0.
//! Thin bored walls (brep-bench `tangent/cylinder-bored-to-a-*-wall` and
//! `tangent/cone-hollowed-to-a-thousandth-wall`, CO7, 74 CO7 as built).
//!
//! A cylinder of radius 5 and height 10 less a coaxial one of radius `5 - w`, and a cone of
//! base radius 5 to its apex at height 10 less one of base radius `5 - w` to the same apex,
//! under the default 1e-5 resolution. Each wall above the resolution is built and holds its
//! closed forms. A wall below it does not exist (Brett 12-12, PF3173: "sub-resolution
//! geometry is gone"): the result is empty, named by a removal warning and recorded with a
//! bound covering the wall's closed-form volume, never built thin or returned empty unnamed.
//! The cone's wall is gone the same way (PF3318: the guard bounds the film between two cones
//! as between two cylinders), coaxial or not, to its apex or a frustum; a cone wall whose
//! thickness square to its generators is just above the resolution is built. Two coaxial
//! cones are one surface by their distance square to the walls, as two planes and two
//! cylinders are (Brett 12-24, D138, PF8382: "measured square to the wall"; PF5236 read the
//! difference of their radii, as the pin does): a wall under the resolution square to it is
//! gone, though it is past it across its flat end.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{cone, cylinder};

fn doc() -> Document {
    Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap())
}

fn world() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn cyl(r: f64, doc: Document) -> Brep {
    cylinder(&world(), Length::from_mm(r), Length::from_mm(10.0), &doc)
        .unwrap()
        .body
}

fn cone_r(r: f64, doc: Document) -> Brep {
    cone_on(&world(), [r, 0.0], doc)
}

/// The cone of base radius `r[0]` to top radius `r[1]`, height 10, on `frame`.
fn cone_on(frame: &Frame, r: [f64; 2], doc: Document) -> Brep {
    cone(frame, r.map(Length::from_mm), Length::from_mm(10.0), &doc)
        .unwrap()
        .body
}

/// The world frame moved `shift` along x and turned `tilt` radians about its x axis.
fn moved(shift: f64, tilt: f64) -> Frame {
    Frame::new(
        Point3::new(shift, 0.0, 0.0),
        Vec3::new(0.0, -tilt.sin(), tilt.cos()),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// A frustum's volume, base radius `a`, top `b`, height `H`.
fn frustum(a: f64, b: f64) -> f64 {
    PI * H * (a * a + a * b + b * b) / 3.0
}

fn run(a: &Brep, b: &Brep, op: BooleanOp, doc: Document) -> Result<Brep, BooleanError> {
    run_done(a, b, op, doc).map(|d| d.body)
}

/// The result with its report; a non-empty body held to the contract.
fn run_done(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    doc: Document,
) -> Result<Done<NoItems>, BooleanError> {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx)?;
    if done.body.faces().next().is_some() {
        scx_check::contract(&done.body, &mut cx, Contacts::Refused)
            .unwrap_or_else(|e| panic!("{op:?}: contract {e:?}"));
    }
    Ok(done)
}

fn measure(b: &Brep) -> (f64, f64) {
    let acc = scx_mass::RelAccuracy::new(1e-9).unwrap();
    let v = scx_mass::volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let a = scx_mass::area(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    (v, a)
}

const H: f64 = 10.0;

fn close(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: {got} against {want}"
    );
}

/// The bored cylinder's volume `πH(5² − r²)` and area `2πH(5 + r) + 2π(5² − r²)`.
fn bored(r: f64) -> (f64, f64) {
    (
        PI * H * (25.0 - r * r),
        2.0 * PI * H * (5.0 + r) + 2.0 * PI * (25.0 - r * r),
    )
}

/// The hollowed cone's volume `πH(5² − r²)/3` and area: both lateral faces `πρ√(ρ² + H²)`
/// and the base ring `π(5² − r²)`.
fn hollowed(r: f64) -> (f64, f64) {
    let side = |rho: f64| PI * rho * (rho * rho + H * H).sqrt();
    (
        PI * H * (25.0 - r * r) / 3.0,
        side(5.0) + side(r) + PI * (25.0 - r * r),
    )
}

#[test]
fn cylinders_bored_to_walls_above_the_resolution_hold_their_closed_forms() {
    let doc = doc();
    // The bench's thousandth, ten-thousandth and thirty-thousandth walls, and two nearer
    // the resolution.
    for w in [1e-3, 1e-4, 3e-5, 2e-5, 1.2e-5] {
        let r = 5.0 - w;
        let got = run(&cyl(5.0, doc), &cyl(r, doc), BooleanOp::Subtract, doc)
            .unwrap_or_else(|e| panic!("wall {w:e}: {e:?}"));
        let (v, a) = measure(&got);
        let (tv, ta) = bored(r);
        close(v, tv, 1e-9, &format!("wall {w:e} volume"));
        close(a, ta, 1e-9, &format!("wall {w:e} area"));
    }
}

#[test]
fn cones_hollowed_to_walls_above_the_resolution_hold_their_closed_forms() {
    let doc = doc();
    // The bench's thousandth wall; 2e-5 to 1.2e-5 were `classify_point` defects before CO7
    // (the middle of the wall is within the resolution of the outer cone, its base is not).
    for w in [1e-3, 2e-5, 1.5e-5, 1.2e-5] {
        let r = 5.0 - w;
        let got = run(&cone_r(5.0, doc), &cone_r(r, doc), BooleanOp::Subtract, doc)
            .unwrap_or_else(|e| panic!("wall {w:e}: {e:?}"));
        let (v, a) = measure(&got);
        let (tv, ta) = hollowed(r);
        close(v, tv, 1e-9, &format!("wall {w:e} volume"));
        close(a, ta, 1e-9, &format!("wall {w:e} area"));
    }
}

#[test]
fn cylinder_and_cone_walls_well_below_the_resolution_are_gone() {
    let doc = doc();
    let r = 5.0 - 1e-6;
    let got = run_done(&cyl(5.0, doc), &cyl(r, doc), BooleanOp::Subtract, doc)
        .unwrap_or_else(|e| panic!("cylinder: {e:?}"));
    crate::x::gone(&got, bored(r).0, "cylinder");
    assert_eq!(got.body.removed().len(), 1, "cylinder: one record");
    // The cones' film is bounded as the cylinders' (PF3318): gone, named, one record.
    let got = run_done(&cone_r(5.0, doc), &cone_r(r, doc), BooleanOp::Subtract, doc)
        .unwrap_or_else(|e| panic!("cone: {e:?}"));
    crate::x::gone(&got, hollowed(r).0, "cone");
    assert_eq!(got.body.removed().len(), 1, "cone: one record");
}

#[test]
fn cone_walls_off_axis_or_of_frusta_below_the_resolution_are_gone() {
    let doc = doc();
    // (inner base radius less, shift along x, tilt about x, top radius of the outer cone):
    // coaxial frusta, an inner cone moved off the axis, one turned, a frustum both.
    for (w, shift, tilt, top) in [
        (5e-6, 0.0, 0.0, 2.0),
        (4e-6, 2e-6, 0.0, 0.0),
        (3e-6, 0.0, 4e-7, 0.0),
        (4e-6, 2e-6, 2e-7, 2.0),
    ] {
        let what = format!("w {w:e} shift {shift:e} tilt {tilt:e} top {top}");
        let inner_top = if top == 0.0 { 0.0 } else { top - w };
        let outer = cone_on(&world(), [5.0, top], doc);
        let inner = cone_on(&moved(shift, tilt), [5.0 - w, inner_top], doc);
        let got = run_done(&outer, &inner, BooleanOp::Subtract, doc)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        // The outer's volume less the inner's is no more than what is removed.
        crate::x::gone(&got, frustum(5.0, top) - frustum(5.0 - w, inner_top), &what);
        // One record per removed film (PF3679), as the cylinders under the same move: the
        // wall, and where the inner is turned, the wedge between the bases and between the
        // frusta's tops.
        let films = if tilt == 0.0 {
            1
        } else if top == 0.0 {
            2
        } else {
            3
        };
        assert_eq!(
            got.body.removed().len(),
            films,
            "{what}: {:?}",
            got.body.removed()
        );
    }
}

#[test]
fn cone_walls_just_above_the_resolution_square_to_their_generators_are_built() {
    let doc = doc();
    // The wall square to the generators is `w cos a`: to the apex (`tan a = 1/2`) 1.2e-5
    // stands 1.073e-5 thick; the frustum (`tan a = 3/10`) at 1.1e-5 stands 1.054e-5.
    for (w, top) in [(1.2e-5, 0.0), (1.1e-5, 2.0)] {
        let inner_top = if top == 0.0 { 0.0 } else { top - w };
        let outer = cone_on(&world(), [5.0, top], doc);
        let inner = cone_on(&world(), [5.0 - w, inner_top], doc);
        let got = run(&outer, &inner, BooleanOp::Subtract, doc)
            .unwrap_or_else(|e| panic!("w {w:e} top {top}: {e:?}"));
        let (v, _) = measure(&got);
        close(
            v,
            frustum(5.0, top) - frustum(5.0 - w, inner_top),
            1e-9,
            &format!("w {w:e} top {top} volume"),
        );
    }
}

#[test]
fn cone_walls_under_the_resolution_square_to_them_are_gone_though_past_it_across() {
    let doc = doc();
    // D138 (PF8382): the wall `w` across stands `w cos a` square to the generators (to the apex
    // `cos a` 0.894, a frustum 0.958): 0.88 to 0.996 of the resolution here, gone, named, one
    // record no less than the wall. The pin reads `w` and builds the first five.
    for (w, top) in [
        (1.01e-5, 0.0),
        (1.05e-5, 0.0),
        (1.11e-5, 0.0),
        (1.02e-5, 2.0),
        (1.04e-5, 2.0),
        (9.9e-6, 0.0),
        (9.9e-6, 2.0),
    ] {
        let what = format!("w {w:e} top {top}");
        let inner_top = if top == 0.0 { 0.0 } else { top - w };
        let outer = cone_on(&world(), [5.0, top], doc);
        let inner = cone_on(&world(), [5.0 - w, inner_top], doc);
        let got = run_done(&outer, &inner, BooleanOp::Subtract, doc)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        crate::x::gone(&got, frustum(5.0, top) - frustum(5.0 - w, inner_top), &what);
        assert_eq!(got.body.removed().len(), 1, "{what}: one record");
    }
}

#[test]
fn apex_cone_walls_just_past_the_resolution_square_to_their_generators_are_built() {
    let doc = doc();
    // PF3843: 1.13e-5 and 1.15e-5 across stand 1.011e-5 and 1.029e-5 square to the
    // generators at the base, thinning to the apex both cones share: every inside point of
    // the inner wall near the apex is within the coincidence of the outer cone, and its exact
    // height off it places the wall (main refused `ThinWall`). Built to the closed form, as
    // the pin builds it.
    for w in [1.13e-5, 1.15e-5] {
        let got = run(
            &cone_r(5.0, doc),
            &cone_r(5.0 - w, doc),
            BooleanOp::Subtract,
            doc,
        )
        .unwrap_or_else(|e| panic!("w {w:e}: {e:?}"));
        let (v, a) = measure(&got);
        let (tv, ta) = hollowed(5.0 - w);
        close(v, tv, 1e-9, &format!("w {w:e} volume"));
        close(a, ta, 1e-9, &format!("w {w:e} area"));
    }
}

/// The cone of base radius `r[0]` to top radius `r[1]`, height `h`, on the world frame.
fn cone_tall(r: [f64; 2], h: f64, doc: Document) -> Brep {
    cone(&world(), r.map(Length::from_mm), Length::from_mm(h), &doc)
        .unwrap()
        .body
}

/// `a op b`, unwrapped.
fn made(a: &Brep, b: &Brep, op: BooleanOp, doc: Document) -> Brep {
    run(a, b, op, doc).unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
}

/// The shell `O - I`, `O` the cone to `top`, `I` coaxial `ww` inside it, and the cone `J` a
/// further `dl` out from `I` (under the resolution from `I` square to the generators, past it
/// across), with `I`'s volume and the film's between `I` and `J`.
fn shell_and_band(top: f64, ww: f64, dl: f64, doc: Document) -> (Brep, Brep, f64, f64) {
    let it = |r: f64| if top == 0.0 { 0.0 } else { top - (5.0 - r) };
    let (ri, rj) = (5.0 - ww, 5.0 - ww + dl);
    let shell = made(
        &cone_on(&world(), [5.0, top], doc),
        &cone_on(&world(), [ri, it(ri)], doc),
        BooleanOp::Subtract,
        doc,
    );
    let band = cone_on(&world(), [rj, it(rj)], doc);
    (
        shell,
        band,
        frustum(ri, it(ri)),
        frustum(rj, it(rj)) - frustum(ri, it(ri)),
    )
}

#[test]
fn a_shell_against_a_cone_within_the_resolution_of_its_inner_wall_reads_them_as_one() {
    let doc = doc();
    // D138 (PF8382; was PF5236, PF3843 review FIX1): shell `S = O - I` and `J` a cone `dl` across
    // out from `I`, under the resolution square to the walls: `S`'s inner wall and `J` are one
    // surface. `S ∩ J` would be the film between them: gone, named, recorded. `S - J` and
    // `J - S` keep one of the two walls, each within the film of the truth `O - J` and `I`.
    for (top, ww, dl) in [
        (0.0, 5e-5, 1.02e-5),
        (0.0, 5e-5, 1.05e-5),
        (0.0, 5e-5, 1.11e-5),
        (0.0, 1e-3, 1.05e-5),
        (2.0, 5e-5, 1.02e-5),
        (2.0, 1e-3, 1.04e-5),
    ] {
        let what = format!("top {top} ww {ww:e} dl {dl:e}");
        let (shell, band, inner, film) = shell_and_band(top, ww, dl, doc);
        let got = run_done(&shell, &band, BooleanOp::Intersect, doc)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        crate::x::gone(&got, film, &what);
        for (name, a, b, want) in [
            ("S-J", &shell, &band, frustum(5.0, top) - inner - film),
            ("J-S", &band, &shell, inner),
        ] {
            let got = measure(&made(a, b, BooleanOp::Subtract, doc)).0;
            // the measure's own accuracy with it
            let within = film * 1.001 + 1e-9 * want;
            assert!((got - want).abs() <= within, "{what} {name}: {got}, {want}");
        }
    }
    // Past the resolution square to the walls the film is a solid and each result the truth.
    for (top, dl) in [(0.0, 1.13e-5), (2.0, 1.05e-5)] {
        let what = format!("top {top} dl {dl:e}");
        let (shell, band, inner, film) = shell_and_band(top, 5e-5, dl, doc);
        let cut = frustum(5.0, top) - inner - film;
        for (name, a, b, op, want) in [
            ("S∩J", &shell, &band, BooleanOp::Intersect, film),
            ("S-J", &shell, &band, BooleanOp::Subtract, cut),
            ("J-S", &band, &shell, BooleanOp::Subtract, inner),
        ] {
            let got = made(a, b, op, doc);
            close(measure(&got).0, want, 1e-9, &format!("{what} {name}"));
        }
    }
}

#[test]
fn a_cone_and_one_a_hair_taller_unite_to_the_taller_and_meet_in_the_lower_either_way_round() {
    let doc = doc();
    // PF5236 (was PF3843 review FIX3; the 12-17 ruling): `O` and a cone on its base to an apex
    // `dl` higher are one surface where they stand within the resolution square to the walls,
    // `dl sin a` at the taller apex (`sin a` 0.447, D138), and their apexes part past the zone. The selection keeps one copy; the one that bounds the exact
    // result stands, whichever operand comes first: the union is the taller cone and the
    // intersection `O`, each to its closed form, nothing recorded. (The pin keeps the first
    // operand's copy: low first, the union is `O`, its tip dropped unnamed; docs/12
    // `cone-union-taller-apex-status`. Before, scx kept the first operand's copy too and
    // recorded the dropped tip.) Under the zone (5e-6) the apexes are one vertex: nothing
    // recorded either way.
    let low = cone_tall([5.0, 0.0], H, doc);
    for dl in [1.5e-5, 1.9e-5, 2.1e-5, 2.2e-5] {
        let high = cone_tall([5.0, 0.0], H + dl, doc);
        let tall = PI * (H + dl) * 25.0 / 3.0;
        for (name, a, b) in [("low first", &low, &high), ("taller first", &high, &low)] {
            for (op, want) in [
                (BooleanOp::Union, tall),
                (BooleanOp::Intersect, frustum(5.0, 0.0)),
            ] {
                let what = format!("dl {dl:e} {name} {op:?}");
                let got = made(a, b, op, doc);
                assert!(got.removed().is_empty(), "{what}: {:?}", got.removed());
                close(measure(&got).0, want, 1e-9, &what);
            }
        }
    }
    let high = cone_tall([5.0, 0.0], H + 5e-6, doc);
    for (name, a, b) in [("low first", &low, &high), ("taller first", &high, &low)] {
        let got = run_done(a, b, BooleanOp::Union, doc).unwrap();
        assert!(
            got.body.removed().is_empty(),
            "5e-6 {name}: {:?}",
            got.body.removed()
        );
    }
}

#[test]
fn a_cone_unioned_with_one_taller_past_the_resolution_square_to_the_walls_is_the_taller() {
    let doc = doc();
    // `O` and a cone on its base to an apex 2.3e-5 higher part by 1.029e-5 square to the walls
    // at the taller apex, past the resolution: two surfaces, the taller holding the
    // other. Their union is the taller cone either way round, to its closed form, nothing
    // recorded. The pin refuses both orders (`Status(1001)`, docs/12
    // `cone-union-taller-apex-status`).
    let dl = 2.3e-5;
    let low = cone_tall([5.0, 0.0], H, doc);
    let high = cone_tall([5.0, 0.0], H + dl, doc);
    let tall = PI * (H + dl) * 25.0 / 3.0;
    for (name, a, b) in [("low first", &low, &high), ("taller first", &high, &low)] {
        let got = made(a, b, BooleanOp::Union, doc);
        assert!(got.removed().is_empty(), "{name}: {:?}", got.removed());
        close(measure(&got).0, tall, 1e-9, name);
    }
}

#[test]
fn an_opened_film_does_not_hide_another_lump_of_the_result() {
    let doc = doc();
    // PF3843 review FIX2: the empty result's witness passes over only the opened film's own
    // vertices. A cone with a far block less the cone hollowing it to a 9e-6 wall (gone):
    // the block remains. Two such cones less one film-thin and one 3e-5 inner: the 3e-5 shell
    // remains. The block less a corner cube: the rest of the block.
    let w = 9e-6;
    let at = |x: f64, y: f64, z: f64| {
        Frame::new(
            Point3::new(x, y, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let cube = |f: &Frame| {
        scx_testkit::bodies::made::block(f, [Length::from_mm(2.0); 3], &doc)
            .unwrap()
            .body
    };
    let outer = cone_r(5.0, doc);
    let inner = cone_r(5.0 - w, doc);
    let a = made(&outer, &cube(&at(20.0, 0.0, 0.0)), BooleanOp::Union, doc);
    let got = run_done(&a, &inner, BooleanOp::Subtract, doc).unwrap();
    close(measure(&got.body).0, 8.0, 1e-9, "block");
    crate::x::removal_recorded(&got, frustum(5.0, 0.0) - frustum(5.0 - w, 0.0), "block");
    let cut = made(&inner, &cube(&at(21.0, 1.0, 1.0)), BooleanOp::Union, doc);
    let got = run_done(&a, &cut, BooleanOp::Subtract, doc).unwrap();
    close(measure(&got.body).0, 7.0, 1e-9, "corner cut");
    let far = at(40.0, 0.0, 0.0);
    let pair = made(
        &outer,
        &cone_on(&far, [5.0, 0.0], doc),
        BooleanOp::Union,
        doc,
    );
    let inners = made(
        &inner,
        &cone_on(&far, [5.0 - 3e-5, 0.0], doc),
        BooleanOp::Union,
        doc,
    );
    let got = run_done(&pair, &inners, BooleanOp::Subtract, doc).unwrap();
    close(
        measure(&got.body).0,
        frustum(5.0, 0.0) - frustum(5.0 - 3e-5, 0.0),
        1e-9,
        "3e-5 shell",
    );
}
