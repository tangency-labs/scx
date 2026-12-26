// Written for solidcorex. Apache-2.0.
//! The shells of #25032 (#13704): an open face smooth to a wall that stays. Where the wall's
//! offset reaches the open face's surface, the face stays up to there; where the wall's round
//! only touches a flat open face and its offset cannot reach it, the wall ends in a flat face.
//! Each against its closed forms.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{asin, cos, sin};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, offset_faces, shell};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

/// Seams at +X, and where an app puts them.
const SEAMS: [f64; 2] = [0.0, 0.6131];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The frame at `o` about +Z with its x axis `seam` radians off +X.
fn about(o: [f64; 3], seam: f64) -> Frame {
    frame(o, [0.0, 0.0, 1.0], [cos(seam), sin(seam), 0.0])
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    with_cx(|cx| scx_make::block(&about(o, 0.0), s.map(mm), cx))
        .unwrap()
        .body
}

fn cylinder(o: [f64; 3], r: f64, h: f64, seam: f64) -> Brep {
    with_cx(|cx| scx_make::cylinder(&about(o, seam), mm(r), mm(h), cx))
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// The cylinder r 5, 10 high on `o`, under the half ball r 5.
fn capsule(o: [f64; 3], seam: f64) -> Brep {
    let ball = with_cx(|cx| scx_make::sphere(&about([o[0], o[1], o[2] + 10.0], seam), mm(5.0), cx));
    op(
        &cylinder(o, 5.0, 10.0, seam),
        &ball.unwrap().body,
        BooleanOp::Union,
    )
}

/// `body` with the edges whose middles lie where `at` says rounded by `r`.
fn rounded(body: &Brep, r: f64, at: impl Fn(Point3) -> bool) -> Brep {
    let edges = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.1, 0.5, 0.8]
                .iter()
                .all(|s| at(curve.point(interval.min() + s * interval.length()))),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend_with(body, &[ask], &BlendOptions::default(), cx))
        .unwrap()
        .done
        .body
}

/// The block 20 x 10 x 10 with its top edge at x = 20 rounded by `r`.
fn rounded_block(r: f64) -> Brep {
    rounded(&block([0.0; 3], [20.0, 10.0, 10.0]), r, |p| {
        (p.x - 20.0).abs() < 1e-9 && (p.z - 10.0).abs() < 1e-9
    })
}

fn on(b: &Brep, f: impl Fn(&Surface) -> bool) -> Vec<FaceId> {
    b.faces()
        .filter(|x| f(x.surface()))
        .map(scx_brep::Face::id)
        .collect()
}

fn domes(b: &Brep) -> Vec<FaceId> {
    on(b, |s| matches!(s, Surface::Sphere(_)))
}

/// The plane face through `p` with the normal `n`, either way.
fn flat(b: &Brep, p: Point3, n: Vec3) -> Vec<FaceId> {
    let found = on(b, |s| {
        matches!(s, Surface::Plane(s) if s.frame().z().as_vec().cross(n).length() < 1e-9
            && (s.frame().origin() - p).dot(n).abs() < 1e-9)
    });
    assert_eq!(found.len(), 1);
    found
}

fn level(b: &Brep, z: f64) -> Vec<FaceId> {
    flat(b, Point3::new(0.0, 0.0, z), Vec3::new(0.0, 0.0, 1.0))
}

fn near(got: f64, want: f64, case: &str) {
    assert!(
        (got - want).abs() < 1e-9 * want.abs(),
        "{case}: {got} {want}"
    );
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-11).unwrap();
    volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn skin(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-11).unwrap();
    area(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn try_shell(b: &Brep, open: &[FaceId], t: f64) -> Result<Brep, OffsetError> {
    with_cx(|cx| shell(b, open, mm(-t), Join::Extend, cx)).map(|d| d.body)
}

/// `b` shelled `t` inward, open at `open`: a solid of volume `want`.
fn shelled(b: &Brep, open: &[FaceId], t: f64, want: f64, case: &str) -> Brep {
    let made = try_shell(b, open, t).unwrap_or_else(|e| panic!("{case}: {e:?}"));
    let found = with_cx(|cx| scx_check::check(&made, cx, Scope::Import)).unwrap();
    assert_eq!(found.class, Class::Solid, "{case}");
    near(vol(&made), want, case);
    made
}

/// The volume of the capsule's shell by `t` open at its dome, and how far above the dome's
/// base the inner wall meets the dome.
fn capsule_shell(t: f64) -> (f64, f64) {
    let r = 5.0 - t;
    let h = (25.0 - r * r).sqrt();
    let cap = 5.0 - h;
    let v = 1000.0 * PI / 3.0 - PI * r * r * (10.0 - t + h) - PI * cap * cap * (15.0 - cap) / 3.0;
    (v, h)
}

/// The pin's `a_capsule_shelled_open_at_its_dome_keeps_the_dome_up_to_the_inner_wall`.
#[test]
fn a_capsule_open_at_its_dome_keeps_the_dome_up_to_the_inner_wall() {
    near(capsule_shell(1.0).0, 124.0 * PI, "1");
    near(capsule_shell(2.0).0, 662.0 * PI / 3.0, "2");
    for (o, t) in [
        ([0.0; 3], 1.0),
        ([0.0; 3], 2.0),
        ([0.0; 3], 4.5),
        ([2.0e3, -1.0e3, 3.0e3], 1.0),
    ] {
        for seam in SEAMS {
            let case = format!("{o:?} wall {t} seam {seam}");
            let (v, h) = capsule_shell(t);
            let b = capsule(o, seam);
            let made = shelled(&b, &domes(&b), t, v, &case);
            let r = 5.0 - t;
            let a = 125.0 * PI + 10.0 * PI * h + 2.0 * PI * r * (10.0 - t + h) + PI * r * r;
            near(skin(&made), a, &case);
            // One zone of the sphere stays, up to the inner wall.
            let zone = domes(&made);
            assert_eq!(zone.len(), 1, "{case}");
            let up = made.face(zone[0]).unwrap().uses().flat_map(|u| {
                let e = u.edge();
                [e.start().point().z, e.end().point().z]
            });
            let up = up.fold(f64::MIN, f64::max);
            assert!((up - (o[2] + 10.0 + h)).abs() < 1e-8, "{case}: {up}");
        }
    }
}

/// The capsule with its dome split by the plane through `p` with the normal `n`.
fn split_dome(p: [f64; 3], n: [f64; 3], seam: f64) -> Brep {
    let b = capsule([0.0; 3], seam);
    let plane = Surface::Plane(Plane::new(frame(p, n, [0.3, 1.0, 0.1])));
    with_cx(|cx| split_faces(&b, &domes(&b), &[Tool::Surface(&plane)], cx))
        .unwrap()
        .body
}

/// The pin's `a_capsule_whose_open_dome_is_two_faces_still_shells_with_its_rim_bridged`, with
/// another answer (`bug:capsule-shell-bridges-split-dome`): the pin cuts the body flat at the
/// dome's base (106 pi), because the wall's offset meets the dome on the cap, past the band it
/// borders. The cap and the band are one sphere, so the dome opens as it does in one face:
/// 124 pi.
#[test]
fn a_dome_in_two_faces_opens_as_one_does() {
    for seam in SEAMS {
        // Below, at and above the parallel the wall reaches, and across it.
        for (z, lean) in [(12.0, 0.0), (13.0, 0.0), (14.5, 0.0), (12.0, 0.3)] {
            for t in [1.0, 2.0] {
                let b = split_dome([0.0, 0.0, z], [lean, 0.0, 1.0], seam);
                assert_eq!(domes(&b).len(), 2);
                let case = format!("split at {z}, {lean} wall {t} seam {seam}");
                shelled(&b, &domes(&b), t, capsule_shell(t).0, &case);
            }
        }
    }
}

/// A split that meets the dome's base leaves vertices on the rim the wall ends at, and one
/// through the top ends at the sphere's pole: the dome opens as it does in one face all the
/// same. Every piece reaches the base, so what is left of the dome is in as many (row `PF7489`),
/// and the rest of the shell, two sides and two flats, is the whole dome's.
#[test]
fn a_dome_split_down_to_its_base_opens_as_one_does() {
    for seam in SEAMS {
        for t in [1.0, 2.0] {
            let whole = capsule([0.0; 3], seam);
            let (want, case) = (capsule_shell(t).0, format!("wall {t} seam {seam}"));
            let one = shelled(&whole, &domes(&whole), t, want, &case);
            assert_eq!(one.faces().count(), 5, "{case}");
            for (x, n) in [
                (0.0, [1.0, 0.0, 0.0]),
                (3.0, [1.0, 0.0, 0.0]),
                (0.0, [0.6, 0.8, 0.0]),
                (1.0, [1.0, 0.0, 0.5]),
            ] {
                let case = format!("split at {x} along {n:?}, {case}");
                let b = split_dome([x, 0.0, 10.0], n, seam);
                // Three where the split leaves the sphere's seam between two of its faces.
                assert!(domes(&b).len() >= 2, "{case}");
                let made = shelled(&b, &domes(&b), t, want, &case);
                assert_eq!(domes(&made).len(), domes(&b).len(), "{case}");
                assert_eq!(made.faces().count(), 4 + domes(&b).len(), "{case}");
            }
        }
    }
}

/// [`split_dome`]'s halves cut again across: four faces at the top.
#[test]
fn a_dome_in_four_faces_about_its_top_opens_as_one_does() {
    for seam in SEAMS {
        let b = split_dome([0.0, 0.0, 10.0], [1.0, 0.0, 0.0], seam);
        let plane = Surface::Plane(Plane::new(frame(
            [0.0, 0.0, 10.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
        )));
        let b = with_cx(|cx| split_faces(&b, &domes(&b), &[Tool::Surface(&plane)], cx))
            .unwrap()
            .body;
        assert!(domes(&b).len() >= 4);
        shelled(&b, &domes(&b), 1.0, 124.0 * PI, &format!("seam {seam}"));
    }
}

/// The pin's `a_slot_shelled_open_at_its_round_end_keeps_the_round_up_to_its_inner_walls`.
#[test]
fn a_slot_open_at_its_round_end_keeps_the_round_up_to_its_inner_walls() {
    for seam in SEAMS {
        let b = op(
            &block([0.0, -5.0, 0.0], [20.0, 10.0, 10.0]),
            &cylinder([20.0, 0.0, 0.0], 5.0, 10.0, seam),
            BooleanOp::Union,
        );
        let round = on(&b, |s| matches!(s, Surface::Cylinder(_)));
        let want = 10.0 * (200.0 + 12.5 * PI) - 8.0 * (164.0 + 25.0 * asin(0.8));
        shelled(&b, &round, 1.0, want, "slot");
    }
}

/// `b` with every face but `stay` moved in by 1 (the extended join): a shell's cavity.
fn moved_in_but(b: &Brep, stay: &[FaceId]) -> Brep {
    let asks: Vec<(FaceId, Length)> = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !stay.contains(f))
        .map(|f| (f, mm(-1.0)))
        .collect();
    with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx))
        .unwrap()
        .body
}

/// PF70: the slot's faces but its round end moved in by 1 (the cavity of
/// [`a_slot_open_at_its_round_end_keeps_the_round_up_to_its_inner_walls`]). The moved side
/// walls cut the round end that stays, so their edges with it are sections, not steps: a
/// step there (reading the round by its tangent plane) took the whole half disc, 862.54
/// against 895.24 for the shell.
#[test]
fn a_slot_moved_in_but_its_round_end_keeps_the_round_up_to_its_inner_walls() {
    for seam in SEAMS {
        let b = op(
            &block([0.0, -5.0, 0.0], [20.0, 10.0, 10.0]),
            &cylinder([20.0, 0.0, 0.0], 5.0, 10.0, seam),
            BooleanOp::Union,
        );
        let round = on(&b, |s| matches!(s, Surface::Cylinder(_)));
        let got = vol(&moved_in_but(&b, &round));
        near(
            got,
            8.0 * (164.0 + 25.0 * asin(0.8)),
            &format!("seam {seam}"),
        );
    }
}

/// PF70, re-read by PF3512: [`rounded_block`]'s faces but its top moved in by 1 is an Offset
/// Face of the round with one of its faces (the end wall), the other (the top) staying: the
/// round is a pick and goes back at r + 1, tangent to the top and the moved end wall (the
/// pin's #25638 `picked_rounds`; probed at ba1011fe0d: 1292.137166941 at r 0.5, 1268.530964915
/// at r 3, [7, 15, 10]). The shell's cavity, where the round's offset steps up to the top or
/// collapses, is [`a_block_with_a_rounded_edge_open_at_its_top_ends_the_wall_flat`].
#[test]
fn a_rounded_block_moved_in_but_its_top_grows_its_round() {
    let cut = |r: f64| r * r * (1.0 - PI / 4.0);
    for r in [0.5, 0.999, 1.0, 1.001, 3.0] {
        let b = rounded_block(r);
        let got = vol(&moved_in_but(&b, &level(&b, 10.0)));
        near(got, 8.0 * (162.0 - cut(r + 1.0)), &format!("{r}"));
    }
}

/// PF1284, re-read by PF3512: a cylinder r 5, 10 high, its bottom rim rounded r 2, with every
/// face but its bottom moved in by 1, is an Offset Face of the round with one of its faces
/// (the side), the bottom staying: the round is a pick and goes back at minor radius 3,
/// tangent to the bottom and to the cylinder r 4 (the pin's #25638 `picked_rounds`; probed at
/// ba1011fe0d: 411.979560275, [4, 5, 3]). The cylinder r 4 from z = 0 to z = 9 less its
/// bottom rim rounded r 3. The shell's cavity, where the round's offset torus steps down to
/// the bottom, is [`a_cylinder_rounded_at_its_bottom_shelled_open_there_steps_down_round_the_torus`].
#[test]
fn a_cylinder_rounded_at_its_bottom_moved_in_but_its_bottom_grows_its_round() {
    // What rounding the rim r by q takes off.
    let off = |r: f64, q: f64| {
        2.0 * PI * (q * q * (r - 0.5 * q) - 0.25 * PI * q * q * (r - q) - q * q * q / 3.0)
    };
    for seam in SEAMS {
        let b = rounded(&cylinder([0.0; 3], 5.0, 10.0, seam), 2.0, |p| {
            p.z.abs() < 1e-9
        });
        let got = vol(&moved_in_but(&b, &level(&b, 0.0)));
        near(got, 144.0 * PI - off(4.0, 3.0), &format!("seam {seam}"));
    }
}

/// PF1284: the same cylinder shelled 1 inward open at its bottom: the round's offset torus
/// steps down to the bottom along the cylinder r 3 (a ring step), then the cylinder r 4 up to
/// z = 9 less its bottom rim rounded r 1. (Moved here from the removed bridge's own tests.)
#[test]
fn a_cylinder_rounded_at_its_bottom_shelled_open_there_steps_down_round_the_torus() {
    let off = |r: f64, q: f64| {
        2.0 * PI * (q * q * (r - 0.5 * q) - 0.25 * PI * q * q * (r - q) - q * q * q / 3.0)
    };
    for seam in SEAMS {
        let b = rounded(&cylinder([0.0; 3], 5.0, 10.0, seam), 2.0, |p| {
            p.z.abs() < 1e-9
        });
        let solid = 250.0 * PI - off(5.0, 2.0);
        let cavity = 9.0 * PI + 128.0 * PI - off(4.0, 1.0);
        shelled(
            &b,
            &level(&b, 0.0),
            1.0,
            solid - cavity,
            &format!("seam {seam}"),
        );
    }
}

/// The volume of [`rounded_block`]'s shell by 1, open at its top: the cavity's section is 18 by
/// 9, less what the round r - 1 and the wall up to the round's crest keep.
fn open_top(r: f64) -> f64 {
    let cut = |r: f64| r * r * (1.0 - PI / 4.0);
    let q = (r - 1.0).max(0.0);
    10.0 * (200.0 - cut(r)) - 8.0 * (162.0 - q - cut(q))
}

/// The pin's `a_box_with_a_rounded_top_edge_open_at_its_top_keeps_its_bridged_rim`, with
/// rounds under, at and over the wall's thickness.
#[test]
fn a_block_with_a_rounded_edge_open_at_its_top_ends_the_wall_flat() {
    near(open_top(3.0), 707.553_093_477_052, "the pin's");
    for r in [0.5, 0.999, 1.0, 1.001, 3.0] {
        let b = rounded_block(r);
        let made = shelled(&b, &level(&b, 10.0), 1.0, open_top(r), &format!("{r}"));
        // The flat face: under the round's crest, or at the wall where the round is smaller
        // than the wall is thick; down by the wall's thickness where the round goes on.
        let x = (20.0 - r).min(19.0);
        let end = flat(&made, Point3::new(x, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let z: Vec<f64> = made
            .face(end[0])
            .unwrap()
            .uses()
            .map(|u| u.edge().start().point().z)
            .collect();
        let (lo, hi) = (
            z.iter().copied().fold(f64::MAX, f64::min),
            z.iter().copied().fold(f64::MIN, f64::max),
        );
        assert!((hi - 10.0).abs() < 1e-9, "{r}: {hi}");
        let floor = if r > 1.0 { 9.0 } else { 1.0 };
        assert!((lo - floor).abs() < 1e-9, "{r}: {lo}");
    }
}

/// The same body turned and moved in space.
#[test]
fn a_rounded_block_turned_in_space_ends_its_wall_flat_alike() {
    let doc = Document::default();
    let to = frame([130.0, -70.0, 20.0], [0.3, -0.5, 0.7], [1.0, 0.2, 0.1]);
    let map: Affine = to.to_affine();
    let mut d = rounded_block(3.0).into_draft();
    d.transform(&map, &doc).unwrap();
    let b = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
    let top = flat(&b, map.apply(Point3::new(0.0, 0.0, 10.0)), to.z().as_vec());
    shelled(&b, &top, 1.0, open_top(3.0), "turned");
}

/// A round the open plane cuts is not ended flat: its offset meets the plane where the plane
/// is deep enough, and where it does not the cavity stays the wall's thickness off the
/// round's end.
#[test]
fn a_round_cut_by_the_open_plane_is_not_ended_flat() {
    let cut = |z: f64| {
        let over = block([-1.0, -1.0, z], [22.0, 12.0, 5.0]);
        op(&rounded_block(3.0), &over, BooleanOp::Subtract)
    };
    // The area under a circle of radius r from its centre to x.
    let under = |r: f64, x: f64| 0.5 * (x * (r * r - x * x).sqrt() + r * r * asin(x / r));
    let b = cut(8.5);
    let solid = 10.0 * (17.0 * 8.5 + 21.0 + under(3.0, 1.5));
    let cavity = 8.0 * (16.0 * 7.5 + 12.0 + under(2.0, 1.5));
    shelled(&b, &level(&b, 8.5), 1.0, solid - cavity, "cut");
    let b = cut(9.5);
    let end = 2.75_f64.sqrt();
    let solid = 10.0 * ((17.0 * 9.5) + 21.0 + under(3.0, 2.5));
    // Up to where the offset round meets the circle of 1 about the round's end, and past it.
    let cavity = 8.0
        * (108.0 + 16.0 * 5.0 / 3.0 + under(2.0, 5.0 / 3.0) + (16.0 + end) * 5.0 / 6.0
            - under(1.0, 5.0 / 6.0));
    shelled(
        &b,
        &level(&b, 9.5),
        1.0,
        solid - cavity,
        "cut beside the crest",
    );
}

/// The pin's `a_capsule_open_at_its_dome_and_at_its_rounded_bottom_bridges_only_the_bottom`.
#[test]
fn a_capsule_open_at_its_dome_and_its_rounded_bottom_ends_flat_at_the_bottom_only() {
    for seam in SEAMS {
        let b = rounded(&capsule([0.0; 3], seam), 2.0, |p| p.z.abs() < 1e-9);
        let solid = 1000.0 * PI / 3.0 - 2.0 * PI * (16.0 - 8.0 / 3.0 - 3.0 * PI);
        near(vol(&b), solid, "solid");
        let quarter = 2.0 * PI * (3.0 + 4.0 / (3.0 * PI)) * PI / 4.0;
        let cavity = 18.0 * PI + quarter + 176.0 * PI + 52.0 * PI / 3.0;
        let mut open = domes(&b);
        open.extend(level(&b, 0.0));
        shelled(&b, &open, 1.0, solid - cavity, &format!("seam {seam}"));
    }
}

/// A cylinder r 5, 10 high, its bottom rim rounded r 2, shelled 1 inward with no face open:
/// the round's torus keeps the frame the blend made it in, with its seam where the cylinder's
/// is, and the offset torus's seam stays there with the offset cylinder's.
#[test]
fn a_round_whose_seam_is_off_its_start_shells_with_its_seam_in_place() {
    // What rounding the rim r by q takes off.
    let off = |r: f64, q: f64| {
        2.0 * PI * (q * q * (r - 0.5 * q) - 0.25 * PI * q * q * (r - q) - q * q * q / 3.0)
    };
    let want = 250.0 * PI - off(5.0, 2.0) - (128.0 * PI - off(4.0, 1.0));
    for seam in [0.0, 0.6131, 2.0, -1.3] {
        let b = rounded(&cylinder([0.0; 3], 5.0, 10.0, seam), 2.0, |p| {
            p.z.abs() < 1e-9
        });
        shelled(&b, &[], 1.0, want, &format!("seam {seam}"));
    }
}

/// PF771: #25032's capsule with its dome made of two half balls, each its own sphere (the
/// cylinder r 5 joined to the ball cut by `x < 0` and then to the ball cut by `x > 0`),
/// shelled open at the dome. The union joins the halves into one face on one sphere, which
/// passed the pole once per half; the pole is passed once, and the dome opens as it does in
/// one face: 124 pi at 1 mm and 662 pi / 3 at 2 mm, as the pin gives (an ops probe of the
/// same body).
#[test]
fn a_dome_of_two_half_balls_opens_as_one_does() {
    for seam in SEAMS {
        let half = |x0: f64| {
            let ball = with_cx(|cx| scx_make::sphere(&about([0.0, 0.0, 10.0], seam), mm(5.0), cx))
                .unwrap()
                .body;
            op(
                &ball,
                &block([x0, -6.0, 10.0], [6.0, 12.0, 6.0]),
                BooleanOp::Intersect,
            )
        };
        let side = cylinder([0.0; 3], 5.0, 10.0, seam);
        let b = op(
            &op(&side, &half(-6.0), BooleanOp::Union),
            &half(0.0),
            BooleanOp::Union,
        );
        near(vol(&b), 1000.0 * PI / 3.0, "the two half balls' capsule");
        assert_eq!(domes(&b).len(), 1, "seam {seam}");
        for t in [1.0, 2.0] {
            let case = format!("two half balls, wall {t} seam {seam}");
            shelled(&b, &domes(&b), t, capsule_shell(t).0, &case);
        }
    }
}

/// PF771: a concave round beside a flat open face. The L of the block 20 x 10 x 5 and the
/// upright 5 x 10 x 15, its inside edge at x = 5, z = 5 rounded r 3 (the cylinder about
/// x = 8, z = 8, tangent to the base's top z = 5 along x = 8), shelled `t` inward and open
/// at that top. The round's offset, r 3 + t about the same line, comes back through the open
/// plane, so the wall ends flat at the round's edge as for a convex round: the cavity steps
/// square up from the round's offset (z = 5 - t at x = 8) to the opening, as the pin gives
/// (an ops probe of the same body: 731.845130 and 1211.123890). The cavity's section across
/// y, `10 - 2t` deep, from x = t: up to the upright's top's offset `15 - t` to x = 5 - t,
/// under the round's offset from there to x = 8, and up to the opening from there to the
/// end wall's offset at x = 20 - t.
#[test]
fn a_concave_round_beside_a_flat_open_face_ends_the_wall_flat() {
    let base = op(
        &block([0.0; 3], [20.0, 10.0, 5.0]),
        &block([0.0; 3], [5.0, 10.0, 15.0]),
        BooleanOp::Union,
    );
    let b = rounded(&base, 3.0, |p| {
        (p.x - 5.0).abs() < 1e-9 && (p.z - 5.0).abs() < 1e-9
    });
    let solid = 1500.0 + 10.0 * (9.0 - 9.0 * PI / 4.0);
    near(vol(&b), solid, "the rounded L");
    for t in [1.0, 2.0] {
        let r: f64 = 3.0 + t;
        let section = (5.0 - 2.0 * t) * (15.0 - 2.0 * t) + (8.0 - (5.0 - t)) * (8.0 - t)
            - PI * r * r / 4.0
            + (20.0 - t - 8.0) * (5.0 - t);
        let cavity = (10.0 - 2.0 * t) * section;
        let case = format!("concave round, wall {t}");
        shelled(&b, &level(&b, 5.0), t, solid - cavity, &case);
    }
}

/// The cases `316-shell-open-beside-a-bottom-round-*` (tangency-labs/solidcraft#316): a 40 x 30
/// x 10 box, its bottom outline rounded `r` (the four rounds mitred at the corners), shelled 2
/// open at the bottom. With `r` at most the wall every round's offset collapses: the rounds go
/// together, their mitres with them, and the cavity is the sharp box 36 x 26 x 8. The outside
/// is the box less the mitred rounds, `(1 - pi/4) r^2 (140 - 8c)`, `c = r (10 - 3 pi) / (3 (4 -
/// pi))`. The pin builds both (row `PF1404`).
#[test]
fn a_box_rounded_round_its_bottom_no_more_than_the_wall_shells_open_there_sharp_inside() {
    for r in [1.5, 2.0] {
        let b = rounded(&block([0.0; 3], [40.0, 30.0, 10.0]), r, |p| {
            p.z.abs() < 1e-9
        });
        let c = r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
        let outside = 12000.0 - (1.0 - PI / 4.0) * r * r * (140.0 - 8.0 * c);
        near(vol(&b), outside, &format!("solid {r}"));
        shelled(
            &b,
            &level(&b, 0.0),
            2.0,
            outside - 7488.0,
            &format!("r {r}"),
        );
    }
}

/// The box 40 x 30 x 10 rounded round its bottom by `r`, more than the wall 2, shelled 2 open
/// at the bottom (solidcraft#316's R2.4 case). Each round moves in to radius `r - 2`, and the
/// cavity steps square down from it to the opening along the bottom's normal; at each corner
/// the two steps meet in a mitre, their walls along the corner's line, and the mitred rounds'
/// edge ends on top of it. The cavity is the box 36 x 26 x 6 standing 2 above the bottom, its
/// bottom rounded `r - 2` with mitres, on the slab under the bottom face; the outside is the
/// mitred box as in the case above. The pin builds it (raw counts 22/44/24).
#[test]
fn a_box_rounded_round_its_bottom_more_than_the_wall_shells_open_there_with_mitred_steps() {
    let mitred = |r: f64, perimeter: f64| {
        let c = r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
        (1.0 - PI / 4.0) * r * r * (perimeter - 8.0 * c)
    };
    for r in [2.4, 3.0, 4.0] {
        let b = rounded(&block([0.0; 3], [40.0, 30.0, 10.0]), r, |p| {
            p.z.abs() < 1e-9
        });
        let outside = 12000.0 - mitred(r, 140.0);
        let cavity =
            36.0 * 26.0 * 6.0 - mitred(r - 2.0, 124.0) + (40.0 - 2.0 * r) * (30.0 - 2.0 * r) * 2.0;
        let made = shelled(
            &b,
            &level(&b, 0.0),
            2.0,
            outside - cavity,
            &format!("r {r}"),
        );
        let counts = [
            made.faces().len(),
            made.edges().len(),
            made.vertices().len(),
        ];
        assert_eq!(counts, [22, 44, 24], "r {r}");
    }
}
