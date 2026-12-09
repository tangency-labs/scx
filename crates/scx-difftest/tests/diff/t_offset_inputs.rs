// Written for solidcorex. Apache-2.0.
//! Offsets of bodies made once with the pin (`tests/data/offset-inputs`).
//!
//! `nurbs_lens`: the cylinder of radius 10 and height 20 less a degree-2 loft through three
//! circles about the vertical through (-30, 0) (radius 11 at z = -1, 15 at 11, 23 at 23): a
//! lens on the loft's rational spline off the top rim, its material outside (PF1651, the NURBS
//! half of PF1265). Shelled closed by `d`, the pin builds every `d`; from `d = 1` on the moved
//! rim keeps more than `d` from the loft (by about 0.0088 at `d = 1`), the lens's offset is
//! empty and the shell is the body less the moved cylinder (`scx_offset::lens`'s NURBS lens,
//! decided up front and proved on the offset by a certified lower bound on the distance).
//!
//! `spline_prism_r4`: a spline prism whose cubic top edge the pin rounded 4, the round written
//! as its NURBS form alone (PF2455, the tangent edge carried within the pin's tangent sector).

use std::io::Read as _;

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_offset::Join;

/// The body of `tests/data/offset-inputs/<name>.json.gz` (the pin's record), opened by scx.
fn opened(name: &str) -> Brep {
    let path = format!(
        "{}/tests/data/offset-inputs/{name}.json.gz",
        env!("CARGO_MANIFEST_DIR")
    );
    let gz = std::fs::File::open(&path).unwrap();
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    let j: serde_json::Value = serde_json::from_str(&text).unwrap();
    let tree = super::pin_record::tree(&j["b0"]).unwrap();
    let r = scx_import_sc::record::Brep::from_value(&tree).unwrap();
    let doc = Document::default();
    scx_import_sc::open(&r, scx_import_sc::Trust::Heal, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let (scratch, budget) = (&mut scx_brep::op::Scratch::new(), &mut Budget::unlimited());
    volume(b, accuracy, scratch, budget, &Stop::new())
        .unwrap()
        .value
}

fn shell(b: &Brep, d: f64) -> Brep {
    let doc = Document::default();
    scx_offset::shell(
        b,
        &[],
        Length::from_mm(-d),
        Join::Extend,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// PF1651: past where the lens's offset goes the shell is the body less the moved cylinder
/// (seven faces), at the pin's volumes (1702.305517137 at 1, 2159.502067784 at 1.31,
/// 3065.756728795 at 2, 3632.028804604 at 2.5, 4127.615045708 at 3) and the closed form;
/// short of it (0.5) the face-by-face offset as before (895.773567403, which scx's meets
/// read 1.7e-9 of it apart, as on main; that bar is 2e-9). Refused
/// `TopologyChanges` from `d = 1` on main.
#[test]
fn a_nurbs_lens_with_its_material_outside_shelled_past_its_offset_goes() {
    let body = opened("nurbs_lens");
    assert_eq!(body.faces().len(), 4);
    let whole = vol(&body);
    let doc = Document::default();
    for (d, pin, bar, faces) in [
        (0.5, 895.773567403, 2e-9, None),
        (1.0, 1702.305517137, 1e-9, Some(7)),
        (1.31, 2159.502067784, 1e-9, Some(7)),
        (2.0, 3065.756728795, 1e-9, Some(7)),
        (2.5, 3632.028804604, 1e-9, Some(7)),
        (3.0, 4127.615045708, 1e-9, Some(7)),
    ] {
        let done = shell(&body, d);
        let v = vol(&done);
        assert!(
            (v - pin).abs() <= bar * pin,
            "{d}: {v} against the pin's {pin}"
        );
        if let Some(n) = faces {
            let cavity = core::f64::consts::PI * (10.0 - d) * (10.0 - d) * (20.0 - 2.0 * d);
            assert!(
                (v - (whole - cavity)).abs() <= 1e-9 * whole,
                "{d}: {v} against the closed form"
            );
            assert_eq!(done.faces().len(), n, "{d}");
        }
        let class = scx_check::check(&done, &mut PlainCx::new().cx(&doc), Scope::Import)
            .unwrap()
            .class;
        assert_eq!(class, Class::Solid, "{d}");
        assert_eq!(
            scx_record::encode(&done).unwrap(),
            scx_record::encode(&shell(&body, d)).unwrap(),
            "{d}: the same bytes twice"
        );
    }
}

/// ledger-offset-42: a lens on the loft's spline off the rim of a cylinder's slanted top (the
/// plane tilted 20° about `y`), its material outside, so its neighbours meet in an ellipse, not
/// a circle. Shelled closed by `d`, the pin (303f928276) builds every `d`, dropping the lens
/// from 0.75 on (seven faces); main refused `TopologyChanges` there (`spline_lens` read only a
/// circle meet). Now the moved ellipse's bound (`Oval::below` in `scx_offset::lens`) shows
/// the lens's offset empty, and the shell is the pin's to 1e-9 at every `d`, Solid, the same
/// bytes twice.
#[test]
fn a_nurbs_lens_off_a_slanted_top_shelled_past_its_offset_goes() {
    let body = opened("oval_nurbs_lens");
    assert_eq!(body.faces().len(), 4);
    let doc = Document::default();
    for (d, pin, faces) in [
        (0.5, 793.439808708931, 8),
        (0.75, 1157.877191172615, 7),
        (1.0, 1501.504908647576, 7),
        (1.5, 2128.753636033798, 7),
        (2.0, 2680.046423580319, 7),
        (3.0, 3574.218596331409, 7),
    ] {
        let done = shell(&body, d);
        let v = vol(&done);
        assert!(
            (v - pin).abs() <= 1e-9 * pin,
            "{d}: {v} against the pin's {pin}"
        );
        assert_eq!(done.faces().len(), faces, "{d}");
        let class = scx_check::check(&done, &mut PlainCx::new().cx(&doc), Scope::Import)
            .unwrap()
            .class;
        assert_eq!(class, Class::Solid, "{d}");
        assert_eq!(
            scx_record::encode(&done).unwrap(),
            scx_record::encode(&shell(&body, d)).unwrap(),
            "{d}: the same bytes twice"
        );
    }
}

/// ledger-offset-42: lenses whose neighbours are a plane and a torus. The torus of major radius
/// 20 and minor radius 5 about `z` cut flat at `z = 3` (a sharp rim), notched on that rim by a
/// ball of radius 2 or a cylinder of radius 2 along `y`, both about `(24, 0, 3)`. Shelled closed
/// by `d`, short of the notch's event both build as the pin's (to 1e-9). At `d = 1` the pin
/// refuses both (`EdgeVanishes`; docs/12 `torus-rim-notch-shell-refused`); scx builds the
/// ball's to the truth (the torus of minor radius 4 below `z = 2` less the ball of radius 3,
/// integrated over the torus's section: 3384.2519, within 4e-4 between 80 and 320 panels) and
/// refuses the cylinder's typed (`TopologyChanges`), as on main: the torus lenses were parity
/// already (ledger-offset-28 slice 2), and these pin the plane-torus neighbours.
#[test]
fn lenses_on_a_torus_rim_shell_as_the_pin() {
    let doc = Document::default();
    for (name, pins) in [
        (
            "donut_ball_notch",
            [
                (0.5, 1794.084867911030),
                (0.75, 2614.717981414701),
                (0.9, 3082.579516265143),
            ],
        ),
        (
            "donut_cyl_notch",
            [
                (0.5, 1790.054382797627),
                (0.75, 2608.120907602071),
                (0.9, 3074.321616777685),
            ],
        ),
    ] {
        let body = opened(name);
        assert_eq!(body.faces().len(), 4, "{name}");
        for (d, pin) in pins {
            let done = shell(&body, d);
            let v = vol(&done);
            assert!(
                (v - pin).abs() <= 1e-9 * pin,
                "{name} {d}: {v} against the pin's {pin}"
            );
            assert_eq!(done.faces().len(), 8, "{name} {d}");
        }
    }
    let ball = shell(&opened("donut_ball_notch"), 1.0);
    let truth = 3384.2519;
    assert!((vol(&ball) - truth).abs() <= 1e-3, "{}", vol(&ball));
    let class = scx_check::check(&ball, &mut PlainCx::new().cx(&doc), Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid);
    let cyl = scx_offset::shell(
        &opened("donut_cyl_notch"),
        &[],
        Length::from_mm(-1.0),
        Join::Extend,
        &mut PlainCx::new().cx(&doc),
    );
    assert!(
        matches!(
            cyl,
            Err(scx_offset::OffsetError::Unsupported(
                scx_offset::OffsetUnsupported::TopologyChanges { .. }
            ))
        ),
        "{cyl:?}"
    );
}

/// `roof_nurbs_lens` (ledger-offset-42/43 slice 2): the cylinder of radius 10 about z (0 to 40)
/// under the cylinder of radius 30 along y whose axis is at z = -7.8, less a degree-2 loft
/// notching their rim: a NURBS lens between two rounds, whose moved meet is no plane curve
/// (`scx_offset::lens` `Twin`). Shelled closed by `d`, the pin keeps the lens at 2.75 and
/// drops it from 3 on. Dropped, the offset is the body less the inner solid, the disc of radius
/// `10 - d` under `-7.8 + sqrt((30 - d)^2 - x^2)` above `z = d`, integrated with `x = r sin t`
/// by Simpson's rule (a smooth integrand); the pin's volumes, from its recorder: 2.75
/// 4121.385236365140, 3 4380.304317182677, 3.5 4848.004199690651, 4 5252.604579516091.
#[test]
fn a_roof_lens_between_two_rounds_drops_as_the_pin() {
    let body = opened("roof_nurbs_lens");
    let v0 = vol(&body);
    let kept = shell(&body, 2.75);
    let pin = 4121.385236365140;
    assert!((vol(&kept) - pin).abs() <= 1e-9 * pin, "{}", vol(&kept));
    assert_eq!(kept.faces().len(), 8);
    for (d, pin) in [
        (3.0, 4380.304317182677),
        (3.5, 4848.004199690651),
        (4.0, 5252.604579516091),
    ] {
        let r = 10.0 - d;
        let n = 20_000;
        let h = core::f64::consts::PI / f64::from(n);
        let g = |t: f64| {
            let (sn, cs) = scx_num::fmath::sin_cos(t);
            let x = r * sn;
            2.0 * r * r * cs * cs * (-7.8 + ((30.0 - d) * (30.0 - d) - x * x).sqrt() - d)
        };
        let lo = -core::f64::consts::FRAC_PI_2;
        let mut sum = g(lo) + g(-lo);
        for i in 1..n {
            let w = if i % 2 == 1 { 4.0 } else { 2.0 };
            sum += w * g(lo + f64::from(i) * h);
        }
        let truth = v0 - sum * h / 3.0;
        let done = shell(&body, d);
        let v = vol(&done);
        assert!(
            (v - truth).abs() <= 1e-12 * truth,
            "{d}: {v} against {truth}"
        );
        assert!(
            (v - pin).abs() <= 1e-12 * pin,
            "{d}: {v} against the pin's {pin}"
        );
        assert_eq!(done.faces().len(), 7, "{d}");
    }
}

/// PF2042: `roof_nurbs_lens` shelled closed by 0.5 keeps its lens (eight faces). Every edge of
/// the body is convex, so the inner solid is the intersection of each face's own offset: the
/// cylinder of radius 9.5, under the cylinder of radius 29.5, above `z = 0.5`, and outside the
/// loft's revolution grown by 0.5 (its quadratic meridian through `(ρ, z)` = (11, -1),
/// (13.993289, 13.044201), (23, 23) about the vertical through `(-30, 0)`, offset 0.5 in its
/// plane). Integrated in closed form across `x` (circular segments) and by tanh-sinh along `z`
/// split at every kink, that gives the shell 939.605093444 (the body's own 6838.879680805639
/// agrees with the pin's 6838.879680805624). The pin's is 939.605093393989. scx's offset
/// meridian was fitted within the approximation tolerance and gave 939.605075544 (1.9e-8 off);
/// fitted within a tenth of it, as the pin's `create_offset_surface` does, it is within 1e-9.
#[test]
fn a_roof_lens_kept_shells_to_the_truth() {
    let body = opened("roof_nurbs_lens");
    let done = shell(&body, 0.5);
    let v = vol(&done);
    let (truth, pin) = (939.605_093_444, 939.605_093_393_989);
    assert!((v - truth).abs() <= 1e-9 * truth, "{v} against {truth}");
    assert!((v - pin).abs() <= 1e-9 * pin, "{v} against the pin's {pin}");
    assert_eq!(done.faces().len(), 8);
}

/// ledger-offset-48: lenses whose neighbours are a plane and a spline (`loft_notch_lens`: the
/// loft's top rim notched by a cylinder along `y`; `loft_flat_lens`: the rim cut by the plane
/// `z - x = 29`). Shelled closed by `d`, short of the lens's event both build as the pin's
/// (303f928276, within 6e-8: the loft's offset is a fitted net on both sides); past it the pin
/// refuses (`EdgeVanishes`: its empty-lens route never runs) and scx refuses `TopologyChanges`
/// (`scx_offset::lens` reads no plane-spline meet): parity. The true shell past the event is
/// PF2128 (tier L), docs/12 `spline-rim-lens-shell-refused`.
#[test]
fn lenses_off_a_loft_rim_shell_as_the_pin() {
    let doc = Document::default();
    for (name, pins, past) in [
        (
            "loft_notch_lens",
            &[(1.0, 1801.773623903372), (2.8, 4242.685322741786)][..],
            &[2.9][..],
        ),
        (
            "loft_flat_lens",
            &[(1.0, 1804.647225934965), (1.7, 2871.224304035576)][..],
            &[1.8][..],
        ),
    ] {
        let body = opened(name);
        assert_eq!(body.faces().len(), 4, "{name}");
        for &(d, pin) in pins {
            let done = shell(&body, d);
            let v = vol(&done);
            assert!(
                (v - pin).abs() <= 1e-7 * pin,
                "{name} {d}: {v} against the pin's {pin}"
            );
            assert_eq!(done.faces().len(), 8, "{name} {d}");
        }
        for &d in past {
            let r = scx_offset::shell(
                &body,
                &[],
                Length::from_mm(-d),
                Join::Extend,
                &mut PlainCx::new().cx(&doc),
            );
            assert!(
                matches!(
                    r,
                    Err(scx_offset::OffsetError::Unsupported(
                        scx_offset::OffsetUnsupported::TopologyChanges { .. }
                    ))
                ),
                "{name} {d}: {:?}",
                r.map(|_| ())
            );
        }
    }
}

/// ledger-offset-48: a 20 mm cube whose top edge along `y` is notched by the ball of radius 2
/// about `(21, 10, 21)` (a lens whose neighbours meet in a line), shelled closed by `d`. The
/// pin refuses 0.5 (`VoidsTouch`) and 1.5 to 3 (`LoopGapUncertified`; docs/12
/// `box-edge-ball-notch-shell-refused`). It builds 1 and 1.4, and scx matches it to 1e-12
/// there. scx builds every `d` to the truth: the cube less the inward cavity, the cube
/// `[d, 20 - d]³` less the grown ball. Past the lens's event (`√2 (1 + d) >= 2 + d`, so
/// `d >= √2`) the cavity is the whole cube (13 faces). At 0.5 the ball cuts 0.198676626 from
/// it (a quadrature of the ball past the two planes).
#[test]
fn a_box_edge_notched_by_a_ball_shells_to_the_truth() {
    let body = opened("box_edge_ball_notch");
    assert_eq!(body.faces().len(), 7);
    let whole = vol(&body);
    let doc = Document::default();
    for (d, want, bar, faces) in [
        (0.5, whole - ((19.0 * 19.0 * 19.0) - 0.198676626), 1e-9, 14),
        (1.0, 2167.528889214436, 1e-12, 14),
        (1.4, 2911.049736658261, 1e-12, 14),
        (1.5, whole - (17.0 * 17.0 * 17.0), 1e-12, 13),
        (2.0, whole - (16.0 * 16.0 * 16.0), 1e-12, 13),
        (3.0, whole - (14.0 * 14.0 * 14.0), 1e-12, 13),
    ] {
        let done = shell(&body, d);
        let v = vol(&done);
        assert!((v - want).abs() <= bar * want, "{d}: {v} against {want}");
        assert_eq!(done.faces().len(), faces, "{d}");
        let class = scx_check::check(&done, &mut PlainCx::new().cx(&doc), Scope::Full)
            .unwrap()
            .class;
        assert_eq!(class, Class::Solid, "{d}");
    }
}

/// ledger-offset-48: steps between pieces of one surface other than those `scx_local`'s step
/// builds. `blob_split_side`: a closed C1 cubic NURBS blob (area 109.45) extruded 10, imprinted
/// at `z = 5`, so its side is two pieces of one spline. `torus_split_off_crest`: the torus of
/// major radius 20 and minor radius 5 imprinted at `z = 2`, so it is split off its crest. The
/// pin (303f928276) refuses to offset any of those pieces by 1 or -1 (`ReachUncertified`), and
/// scx refuses `TopologyChanges`: parity, PF2129 (tier L), docs/12
/// `split-spline-face-offset-refused`. The blob's
/// caps build in both, at `1094.5 ± 109.45`.
#[test]
fn steps_between_spline_or_torus_pieces_refuse_as_the_pin() {
    let doc = Document::default();
    for name in ["blob_split_side", "torus_split_off_crest"] {
        let body = opened(name);
        for f in body.faces() {
            for d in [1.0, -1.0] {
                let r = scx_offset::offset_faces(
                    &body,
                    &[(f.id(), Length::from_mm(d))],
                    Join::Extend,
                    &mut PlainCx::new().cx(&doc),
                );
                if matches!(f.surface(), scx_surface::Surface::Plane(_)) {
                    let v = vol(&r.unwrap().body);
                    let want = 1094.5 + 109.45 * d;
                    assert!((v - want).abs() <= 1e-12 * want, "{name} {d}: {v}");
                } else {
                    assert!(
                        matches!(
                            r,
                            Err(scx_offset::OffsetError::Unsupported(
                                scx_offset::OffsetUnsupported::TopologyChanges { .. }
                            ))
                        ),
                        "{name} {:?} {d}: {:?}",
                        f.id(),
                        r.map(|_| ())
                    );
                }
            }
        }
    }
}

/// PF2455: the spline prism (a cubic top edge, `NOTICE`) with that edge rounded 4 by the pin,
/// the round written as its NURBS form alone (as a STEP input holds it), shelled closed by 2
/// inward. The round is tangent to the spline wall only to its fit: the two faces' moves
/// along their edge part by up to 1.5e-5 between its ends, past the zone but within the pin's
/// half-degree tangent sector, so the edge is carried as the pin carries it, not met (main
/// refused `Replace(Section { Stalled })` on that edge). The pin, opening the same record,
/// builds 14 faces, 1653.0034458989760. scx's cavity is 4.0e-5 above the pin's (2.4e-8 of
/// the shell): both shells stand on offset nets fitted to 5e-6, which over the cavity's
/// ~630 mm^2 allows ~3e-3, so the bar is 1e-7 of the shell. The pin's own blend route gives
/// the same cavity as its NURBS route to 6e-15 (897.2434569622674 against 897.2434569622612).
#[test]
fn a_spline_prism_s_nurbs_round_shells_tangent_to_its_wall() {
    let body = opened("spline_prism_r4");
    assert_eq!(body.faces().len(), 7);
    let pin = 1653.003445898976;
    let done = shell(&body, 2.0);
    let v = vol(&done);
    assert!((v - pin).abs() <= 1e-7 * pin, "{v} against the pin's {pin}");
    assert_eq!(done.faces().len(), 14);
    let doc = Document::default();
    let class = scx_check::check(&done, &mut PlainCx::new().cx(&doc), Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid);
    assert_eq!(
        scx_record::encode(&done).unwrap(),
        scx_record::encode(&shell(&body, 2.0)).unwrap(),
        "the same bytes twice"
    );
}

/// PF2456: the same prism with its three straight top edges rounded 1 as well (the pin's
/// body 2543.6286492012127). The pin opens the record with the round as its NURBS form and
/// refuses the shell by 2 (`Collapses`, radius 1 under 2; its own blend route builds
/// 1646.3851922389504). scx refuses it too, by another cause: the r1 rounds drop, and in the
/// extended rebuild the r4 round's extended ring cuts the `x = 20` end wall's ring in a
/// section that loops and crosses itself twice, so the split's imprint does not trace
/// (`Unsupported(Nurbs { site: Imprint })`, PF2456).
#[test]
fn a_spline_prism_s_nurbs_round_with_rounded_rims_refuses_as_the_pin() {
    let body = opened("spline_prism_r4_top");
    assert_eq!(body.faces().len(), 10);
    let doc = Document::default();
    let made = scx_offset::shell(
        &body,
        &[],
        Length::from_mm(-2.0),
        Join::Extend,
        &mut PlainCx::new().cx(&doc),
    );
    assert!(made.is_err(), "PF2456 builds now: check it against truth");
}
