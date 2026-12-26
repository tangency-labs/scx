// Written for solidcorex. Apache-2.0.
//! Pin fixes of fillet and chamfer (research 88, LP1-NG11), each against a closed form:
//!
//! - #18204: a round on a box's top edge, larger than the 0.8 chamfer on the neighbouring
//!   top edge, runs on to the box's end under the chamfer.
//! - #24996: rounds of one radius on one chamfered edge either side of a notch (one cylinder
//!   either side) build, apart and together.
//! - #25137: a round on a notch side's chamfered lower edge ends on the squarer wall on
//!   either side of the notch.
//! - WR-24294: rounds on the upright edges of a cavity sealed inside a block fill its corners.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn area_of(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    let frame = Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::block(
        &frame,
        s.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn blended(case: &str, b: &Brep, edges: Vec<EdgeId>, size: Size, section: Section) -> Brep {
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{case}: {e:?}"))
        .done
        .body
}

/// The edge of `b` through `p`: a sample of its curve within half a step of `p` (the edges
/// sought are lines), `p` not at either end.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let n = 4000;
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let at = |i: u32| {
                    curve.point(interval.min() + interval.length() * f64::from(i) / f64::from(n))
                };
                let step = (1..=n)
                    .map(|i| (at(i) - at(i - 1)).length())
                    .fold(0.0, f64::max);
                (2..n - 1).any(|i| (at(i) - p).length() <= 0.51 * step + 1e-9)
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge at {p:?}"))
        .id()
}

/// The plane face of `b` at height `z`, facing up or down.
fn face_at_height(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => {
                let n = s.frame().z().as_vec();
                n.cross(Vec3::new(0.0, 0.0, 1.0)).length() < 1e-12
                    && (s.frame().origin().z - z).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id()
}

// ------------------------------------------------------------------- #18204

/// What a round of radius `r` on the top edge at y = 4.15 of the 33 x 8.3 x 9.7 box takes
/// off, with the box's top edge at x = 33 chamfered `c` first. The round's section (its
/// spandrel, `v` below the top and `u` in from the side: `u <= w(v) = r - sqrt(r^2 - (r - v)^2)`)
/// runs from x = 0 to the chamfer plane, at x = `33 - c + v` at depth `v`, and no further than
/// the box's end x = 33: to x = `33 - c + min(v, c)`. So it takes
/// `(33 - c) A + int_0^r min(v, c) w(v) dv`, `A = (1 - pi/4) r^2`; with `t = r - v` and
/// `G(t) = (t sqrt(r^2 - t^2) + r^2 asin(t / r)) / 2`, `H(t) = -(r^2 - t^2)^(3/2) / 3`:
/// `int_0^a w = r a - G(r) + G(r - a)` and `int_0^a v w = r a^2 / 2 - r (G(r) - G(r - a)) +
/// H(r) - H(r - a)`.
fn round_beside_chamfer(r: f64, c: f64) -> f64 {
    let g = |t: f64| (t * (r * r - t * t).max(0.0).sqrt() + r * r * fmath::asin(t / r)) / 2.0;
    let h = |t: f64| {
        let s = (r * r - t * t).max(0.0).sqrt();
        -s * s * s / 3.0
    };
    let w = |a: f64| r * a - g(r) + g(r - a);
    let vw = |a: f64| r * a * a / 2.0 - r * (g(r) - g(r - a)) + h(r) - h(r - a);
    let a = c.min(r);
    (33.0 - c) * (1.0 - PI / 4.0) * r * r + vw(a) + c * (w(r) - w(a))
}

/// #18204: a 33 x 8.3 x 9.7 box, its top edge at x = 33 chamfered 0.8, then the top edge at
/// y = 4.15 rounded, from a little under the chamfer to well over it. Over it, the round's
/// lower rail passes below the chamfer's foot and the round runs on to the box's end x = 33,
/// the chamfer trimming it above ([`round_beside_chamfer`]); scx capped it square at the
/// chamfer's top (x = 32.2) instead, a body short of the round. The hair band over it (the
/// pin's 1.3e-5 to 2.5e-5) is [`a_round_in_the_hair_band_over_the_chamfer_builds_to_the_closed_form`].
#[test]
fn a_round_a_hair_larger_than_the_chamfer_beside_it_builds() {
    let (l, w, h) = (33.0_f64, 8.3_f64, 9.7_f64);
    let chamfer = 0.8_f64;
    let chamfered = l * w * h - chamfer * chamfer / 2.0 * w;
    let stock = block([0.0, -w / 2.0, 0.0], [l, w, h]);
    let e = edge_at(&stock, [l, 0.0, h]);
    let b = blended(
        "chamfer",
        &stock,
        vec![e],
        Size::Chamfer(Chamfer::Equal(mm(chamfer))),
        Section::Chord,
    );
    assert!(
        (vol(&b) - chamfered).abs() < 1e-9 * chamfered,
        "{}",
        vol(&b)
    );
    let e = edge_at(&b, [l / 2.0, w / 2.0, h]);
    let round = |r: f64| {
        let ask = BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        with_cx(|cx| blend(&b, &[ask], cx)).map(|m| m.done.body)
    };
    let check = |r: f64, c: &Brep| {
        assert_eq!(class(c), Class::Solid, "r {r}");
        let (took, want) = (chamfered - vol(c), round_beside_chamfer(r, chamfer));
        assert!(
            (took - want).abs() < 1e-9 * want,
            "r {r}: took {took}, want {want}"
        );
    };
    for r in [0.7, 0.8, 0.81, 0.9, 1.3, 1.8] {
        let c = round(r).unwrap_or_else(|e| panic!("r {r}: {e:?}"));
        check(r, &c);
    }
}

/// TG11 (PF527): across the whole hair band, a round of 0.8 + g over the 0.8 chamfer takes
/// off `round_beside_chamfer` (g = 1e-5 to 4e-3, the pin's own 1.3e-5 to 2.5e-5 inside it).
/// Where the box's corner at the chamfer's foot lies on the round's cylinder within tolerance
/// scx once refused (PF527); it builds them all, to the closed form, now.
#[test]
fn a_round_in_the_hair_band_over_the_chamfer_builds_to_the_closed_form() {
    let (l, w, h) = (33.0_f64, 8.3_f64, 9.7_f64);
    let chamfer = 0.8_f64;
    let chamfered = l * w * h - chamfer * chamfer / 2.0 * w;
    let stock = block([0.0, -w / 2.0, 0.0], [l, w, h]);
    let e = edge_at(&stock, [l, 0.0, h]);
    let b = blended(
        "chamfer",
        &stock,
        vec![e],
        Size::Chamfer(Chamfer::Equal(mm(chamfer))),
        Section::Chord,
    );
    let e = edge_at(&b, [l / 2.0, w / 2.0, h]);
    for g in [1e-5, 1.3e-5, 2.0e-5, 2.5e-5, 1e-4, 1e-3, 4e-3] {
        let r = chamfer + g;
        let ask = BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let c = with_cx(|cx| blend(&b, &[ask], cx))
            .unwrap_or_else(|e| panic!("g {g}: {e:?}"))
            .done
            .body;
        assert_eq!(class(&c), Class::Solid, "g {g}");
        let (took, want) = (chamfered - vol(&c), round_beside_chamfer(r, chamfer));
        assert!(
            (took - want).abs() < 1e-9 * want,
            "g {g}: took {took}, want {want}"
        );
    }
}

// ------------------------------------------------------------------- #24996

/// #24996: a 60 x 40 x 25 block, a notch `gap` wide, 2.4 deep and 12.5 tall in the middle of
/// its top +Y edge, and the top loop chamfered 4 across the top and 2 down the sides. The
/// chamfer's lower edges at y = 20, z = 23 run from the block's corners to the notch.
fn chamfered_notch(gap: f64) -> Brep {
    let stock = block([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]);
    let notch = block([-gap / 2.0, 17.6, 12.5], [gap, 2.4, 12.5]);
    let b = with_cx(|cx| boolean(&stock, &notch, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let mid = (30.0 + gap / 2.0) / 2.0;
    let top: Vec<EdgeId> = [
        [0.0, -20.0, 25.0],
        [30.0, 0.0, 25.0],
        [-30.0, 0.0, 25.0],
        [-mid, 20.0, 25.0],
        [mid, 20.0, 25.0],
        [0.0, 17.6, 25.0],
        [-gap / 2.0, 18.8, 25.0],
        [gap / 2.0, 18.8, 25.0],
    ]
    .iter()
    .map(|&p| edge_at(&b, p))
    .collect();
    let along = face_at_height(&b, 25.0);
    blended(
        &format!("gap {gap} chamfer"),
        &b,
        top,
        Size::Chamfer(Chamfer::Distances {
            first: mm(4.0),
            second: mm(2.0),
            along,
        }),
        Section::Chord,
    )
}

/// What an R`r` round takes off the lower edge of the chamfer of [`chamfered_notch`], `length`
/// long, between the side y = 20 and the chamfer `(y - 20) + 2 (z - 23) = 0` (normals 63.43°
/// apart, cos = 1/√5), where each end of the edge is cut by a face of the same 2 : 1 slope
/// running square across it (the pin's closed form, `blend_crossing.rs`).
///
/// Along the edge the round takes the section `r² (tan(φ/2) - φ/2)`, `φ = atan 2`. In the
/// section (`u = y - 20`, `w = z - 23`) the ball's centre is at `(-r, -c)`, `c = r (√5 - 1) / 2`,
/// and above `w = 0` the section lies between the circle and the chamfer up to the chamfer's
/// contact at `w₂ = 2 r / √5 - c`. Each end face has already taken `2 w` of the edge's length
/// at height `w`, so each end gives back `2 ∫₀^w₂ w (r - 2 w - √(r² - (w + c)²)) dw`, in
/// closed form.
fn round_off_chamfer_lower_edge(r: f64, length: f64) -> f64 {
    let s5 = 5.0_f64.sqrt();
    let section = r * r * ((s5 - 1.0) / 2.0 - fmath::atan(2.0) / 2.0);
    let c = r * (s5 - 1.0) / 2.0;
    let w2 = 2.0 * r / s5 - c;
    let f = |s: f64| {
        let root = (r * r - s * s).sqrt();
        -root * root * root / 3.0 - c * (s * root / 2.0 + r * r * fmath::asin(s / r) / 2.0)
    };
    let ends = 2.0 * ((r * w2 * w2 / 2.0 - 2.0 * w2 * w2 * w2 / 3.0) - (f(c + w2) - f(c)));
    section * length - 2.0 * ends
}

/// #24996: rounds of one radius on the chamfer's lower edge either side of the notch lie on
/// one cylinder. Neither reaches the other: each takes off its closed form, and both what the
/// two take off apart. The pin's merge failed with both run-ons cutting the side chamfer at
/// the notch along one curve; it builds them in turns where together they fail.
#[test]
fn rounds_either_side_of_a_notch_in_one_chamfered_edge_build() {
    let one = round_off_chamfer_lower_edge(2.0, 1.0);
    let section = round_off_chamfer_lower_edge(2.0, 2.0) - one;
    assert!(
        (section - 0.257_838_519_411_398_8).abs() < 1e-12,
        "{section}"
    );
    assert!(
        ((section - one) / 2.0 - 0.027_073_321_465_7).abs() < 1e-10,
        "{one}"
    );
    for gap in [4.8, 8.0] {
        let length = 30.0 - gap / 2.0;
        let mid = (30.0 + gap / 2.0) / 2.0;
        let part = chamfered_notch(gap);
        let before = vol(&part);
        let edges = [
            edge_at(&part, [-mid, 20.0, 23.0]),
            edge_at(&part, [mid, 20.0, 23.0]),
        ];
        for n in [1, 2] {
            let case = format!("gap {gap}, {n} rounds");
            let made = blended(
                &case,
                &part,
                edges[..n].to_vec(),
                Size::Radius(mm(2.0)),
                Section::Circle,
            );
            assert_eq!(class(&made), Class::Solid, "{case}");
            let want =
                f64::from(u8::try_from(n).unwrap()) * round_off_chamfer_lower_edge(2.0, length);
            let took = before - vol(&made);
            assert!(
                (took - want).abs() < 1e-6,
                "{case}: took {took}, want {want}"
            );
        }
    }
}

// ------------------------------------------------------------------- #25137

/// What the round `r` on the lower edge of a notch side's chamfer takes, ended on the back wall:
/// `2.4 A - W` of [`round_off_chamfer_lower_edge`].
fn notch_side_round(r: f64) -> f64 {
    let one = round_off_chamfer_lower_edge(r, 1.0);
    let section = round_off_chamfer_lower_edge(r, 2.0) - one;
    2.4 * section - (section - one) / 2.0
}

/// #25137: the lower edge of a notch side's chamfer in [`chamfered_notch`] (gap 4.8, the notch
/// 2.4 deep), at x = ∓2.4, z = 23, y from 17.6 to 20, rounded alone, on either side of the
/// notch.
///
/// At the notch's inner corner (y = 17.6) four faces meet: the notch side, the side chamfer,
/// the back chamfer and the back wall. Neither side edge lies along the other's end face, so
/// scx ends the round on the squarer end face, the back wall y = 17.6 (row `PF922`). At the
/// outer end it ends along the outer chamfer, y = 20 - 2 (z - 23), above the edge, and on the
/// block's side y = 20 below it. In the section (`w = z - 23`) the round keeps the edge's 2.4
/// at `w < 0` and `2.4 - 2 w` at `w > 0`. So it takes its section over 2.4 less one end's `W`
/// of [`round_off_chamfer_lower_edge`]: `2.4 A - W`. It builds past r = 1.9416, where the
/// pin's end needs the whole edge.
///
/// The pin picks the end face by the order of the vertex's edges
/// (`docs/12-solidcore-bugs.md`, `blend-end-wall-by-order-round-the-vertex`). On the x = 2.4
/// side it gives these volumes. On the x = -2.4 side it ends on the back chamfer, carried on
/// below the edge, and takes 0.0370909 / 0.1420243 / 0.4272955 at R0.5 / 1 / 1.8. There it
/// refuses R2 and R2.1 `TooLarge` (`CornersTakeWholeEdge`, naming 1.9016408).
#[test]
fn a_round_on_a_notch_sides_chamfered_lower_edge_ends_on_the_squarer_wall_either_side() {
    let takes = notch_side_round;
    assert!(
        (takes(1.8) - 0.481_501_630_387).abs() < 1e-9,
        "{}",
        takes(1.8)
    );
    let part = chamfered_notch(4.8);
    let before = vol(&part);
    for x in [-2.4, 2.4] {
        let edge = edge_at(&part, [x, 18.8, 23.0]);
        for r in [0.5, 1.0, 1.8, 2.0, 2.1] {
            let case = format!("x {x} R{r}");
            let made = blended(
                &case,
                &part,
                vec![edge],
                Size::Radius(mm(r)),
                Section::Circle,
            );
            assert_eq!(class(&made), Class::Solid, "{case}");
            let took = before - vol(&made);
            assert!(
                (took - takes(r)).abs() < 1e-6,
                "{case}: took {took}, want {}",
                takes(r)
            );
        }
    }
}

/// The same rounds where every face of the part is a net: the volume keeps the closed form and
/// the area is the plain body's, sound in both proof modes, with geometry promotion on and off.
/// The end face taken is the plain body's too, the back wall (row `PF7781`: the round was cut by
/// both end faces, then refused).
#[test]
fn a_round_on_a_notch_sides_chamfered_lower_edge_is_the_same_on_nets() {
    let part = chamfered_notch(4.8);
    let nets = scx_bodyq::nurbs_twin(&part, &[]).unwrap().body;
    let before = vol(&part);
    let mut wrong = Vec::new();
    for x in [-2.4, 2.4] {
        let edge = edge_at(&part, [x, 18.8, 23.0]);
        for r in [0.5, 1.0, 1.9, 2.1] {
            let ask = [BlendAsk {
                edges: vec![edge],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            }];
            let plain = with_cx(|cx| blend(&part, &ask, cx)).unwrap().done.body;
            for proofs in [Proofs::Sample, Proofs::Prove] {
                for off in [false, true] {
                    let case = format!("x {x} R{r} {proofs:?} promotion off {off}");
                    let settings = Settings::new()
                        .with_proofs(proofs)
                        .with_geometry_promotion_disabled(off);
                    let doc = Document::default();
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let made = match blend(&nets, &ask, &mut cx) {
                        Ok(m) => m.done.body,
                        Err(e) => {
                            wrong.push(format!("{case}: {e:?}"));
                            continue;
                        }
                    };
                    let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
                    if report.class != Class::Solid
                        || !report.list.is_empty()
                        || !report.undecided.is_empty()
                    {
                        wrong.push(format!("{case}: {report:?}"));
                    }
                    let counts = [&made, &plain]
                        .map(|b| [b.faces().count(), b.edges().count(), b.vertices().count()]);
                    // a net is not continued past its domain: the cap is a face of its own there,
                    // where the plain body's is part of the back wall
                    let [f, e, v] = counts[1];
                    if counts[0] != [f + 1, e + 1, v] {
                        wrong.push(format!("{case}: faces, edges, vertices {counts:?}"));
                    }
                    let took = before - vol(&made);
                    let want = notch_side_round(r);
                    let more = area_of(&made) - area_of(&plain);
                    if (took - want).abs() > 1e-6 || more.abs() > 1e-5 {
                        wrong.push(format!(
                            "{case}: took {took}, want {want}, area {more} off the plain body's"
                        ));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

// ------------------------------------------------------------------- WR-24294

/// WR-24294: rounds on the upright edges of a cavity sealed inside a block. The block
/// [-20, 20]² x [0, 21] less the cavity [-8, 8] x [-6, 6] x [10, 20] holds 33600 - 1920 =
/// 31680; each R2 round of a right-angled inside corner fills the corner's square less its
/// quarter disc, (1 - π/4) 2², along the cavity's height 10. The round's faces join the
/// cavity's shell, so the cavity stays empty and the corners it fills are material. Each
/// round trades the cavity's upright edge for a face, two lines, two arcs and two vertices
/// (the pin's `blend.rs` test, ported).
#[test]
fn rounds_on_the_upright_edges_of_a_sealed_cavity_fill_its_corners() {
    let corners = [[-8.0, -6.0], [8.0, -6.0], [8.0, 6.0], [-8.0, 6.0]];
    let r = 2.0;
    let stock = block([-20.0, -20.0, 0.0], [40.0, 40.0, 21.0]);
    let cavity = block([-8.0, -6.0, 10.0], [16.0, 12.0, 10.0]);
    let body = with_cx(|cx| boolean(&stock, &cavity, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    assert!((vol(&body) - 31680.0).abs() < 31680.0 * 1e-12);
    for n in [1_usize, 4] {
        let edges: Vec<EdgeId> = corners[..n]
            .iter()
            .map(|&[x, y]| edge_at(&body, [x, y, 15.0]))
            .collect();
        let case = format!("{n} rounds");
        let made = blended(&case, &body, edges, Size::Radius(mm(r)), Section::Circle);
        assert_eq!(class(&made), Class::Solid, "{case}");
        let k = f64::from(u8::try_from(n).unwrap());
        let want = 31680.0 + k * (1.0 - PI / 4.0) * r * r * 10.0;
        let got = vol(&made);
        assert!(
            (got - want).abs() < want * 1e-9,
            "{case}: {got} against {want}"
        );
        assert_eq!(
            [
                made.faces().count(),
                made.edges().count(),
                made.vertices().count()
            ],
            [12 + n, 24 + 3 * n, 16 + 2 * n],
            "{case}"
        );
    }
}
