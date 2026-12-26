// Written for solidcorex. Apache-2.0.
//! The pin's #34114 (tangency-labs/solidcraft#33520): a union with a body of two solid regions
//! keeps the material of both. A block of 20 holds a block of 5 as a region of its own (the
//! cellular merge's cells: two solid regions, volume 8000, the inner block's faces with material
//! on both sides). United with a cylinder of radius 5 about (14, 14) running through the block's
//! height and 1 past each end, the volume is `20^3 + 2 * 25 pi`: the inner block lies clear of
//! the cylinder (its corner nearest the axis is 4 sqrt 2 = 5.66 away) and changes nothing. The
//! pin made the inner block's region a void, 125 short.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean, merge};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Face, FaceSide};
use scx_check::{Class, Finding, Scope};
use scx_mass::{RelAccuracy, face_area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder, sphere};
use scx_testkit::bodies::{Kind, generate};

fn at(o: [f64; 3]) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn solid_regions(b: &Brep) -> usize {
    b.regions().filter(|r| r.is_solid()).count()
}

/// The area of the faces of `b` with material on both sides.
fn area_of_walls(b: &Brep) -> f64 {
    area_of(b.faces().filter(|f| {
        [FaceSide::Front, FaceSide::Back]
            .into_iter()
            .all(|s| f.shell(s).region().is_solid())
    }))
}

fn area_of<'a>(faces: impl Iterator<Item = Face<'a>>) -> f64 {
    faces
        .map(|f| {
            face_area(
                f,
                RelAccuracy::new(1e-10).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .sum()
}

/// `b` passes the full check as a body with walls inside its material: the check names each
/// shell that has a face with material on both sides ([`Finding::NotSolid`], as it does for a
/// merge's own cells), decides everything, and finds nothing else.
fn walled(what: &str, b: &Brep, cx: &mut Cx<'_>) {
    let report = scx_check::check(b, cx, Scope::Full).unwrap();
    assert!(
        report.class == Class::Mixed
            && report.undecided.is_empty()
            && !report.list.is_empty()
            && report
                .list
                .iter()
                .all(|f| matches!(f, Finding::NotSolid { .. })),
        "{what}: {report:?}"
    );
}

#[test]
fn a_union_with_a_body_of_two_solid_regions_keeps_both() {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mm = Length::from_mm;
    let outer = block(&at([0.0; 3]), [20.0; 3].map(mm), &doc).unwrap().body;
    let inner = block(&at([5.0; 3]), [5.0; 3].map(mm), &doc).unwrap().body;
    let two = merge(&[&outer, &inner], &mut cx)
        .unwrap()
        .cells(&mut cx)
        .unwrap()
        .done
        .body;
    assert_eq!(solid_regions(&two), 2);
    walled("the merge's cells", &two, &mut cx);
    assert!((vol(&two) - 8000.0).abs() <= 1e-9 * 8000.0);
    let rod = cylinder(&at([14.0, 14.0, -1.0]), mm(5.0), mm(22.0), &doc)
        .unwrap()
        .body;
    let want = 8000.0 + 50.0 * PI;
    for (first, second) in [(&two, &rod), (&rod, &two)] {
        let got = boolean(first, second, BooleanOp::Union, &mut cx)
            .unwrap_or_else(|e| panic!("{}", e.name()))
            .body;
        let v = vol(&got);
        assert!((v - want).abs() <= 1e-8 * want, "volume {v}, want {want}");
        assert_eq!(solid_regions(&got), 2, "the inner block stays a region");
        walled("the union", &got, &mut cx);
    }
}

/// A block of 20 cut in two cells by the plane x = 10 (two boxes merged), with a box joined to
/// it: one that touches both cells makes one region of all the material, and the wall between
/// them, with that region on both sides, goes; one that touches a single cell leaves the wall.
/// A cut through the wall leaves it either side of the hole; the common part is parted by it.
#[test]
fn a_wall_between_two_regions_goes_where_the_other_body_joins_them() {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let cell =
        |o: [f64; 3], size: [f64; 3]| block(&at(o), size.map(Length::from_mm), &doc).unwrap().body;
    let halves = [0.0, 10.0].map(|x| cell([x, 0.0, 0.0], [10.0, 20.0, 20.0]));
    let two = merge(&[&halves[0], &halves[1]], &mut cx)
        .unwrap()
        .cells(&mut cx)
        .unwrap()
        .done
        .body;
    assert_eq!(solid_regions(&two), 2);
    let across = cell([5.0, 5.0, 5.0], [10.0, 5.0, 25.0]);
    let beside = cell([2.0, 5.0, 15.0], [5.0, 5.0, 15.0]);
    let on_top = cell([5.0, 5.0, 20.0], [10.0, 5.0, 10.0]);
    // a side of this one lies on the wall
    let along = cell([10.0, 5.0, 5.0], [5.0, 5.0, 20.0]);
    for (what, tool, op, want, regions) in [
        ("across", &across, BooleanOp::Union, 8500.0, 1),
        ("beside", &beside, BooleanOp::Union, 8250.0, 2),
        ("on top", &on_top, BooleanOp::Union, 8500.0, 1),
        ("across", &across, BooleanOp::Subtract, 7250.0, 2),
        ("across", &across, BooleanOp::Intersect, 750.0, 2),
        ("beside", &beside, BooleanOp::Intersect, 125.0, 1),
        ("along", &along, BooleanOp::Union, 8125.0, 1),
        ("along", &along, BooleanOp::Subtract, 7625.0, 2),
        ("along", &along, BooleanOp::Intersect, 375.0, 1),
    ] {
        for (first, second) in [(&two, tool), (tool, &two)] {
            if op == BooleanOp::Subtract && core::ptr::eq(first, tool) {
                continue;
            }
            let got = boolean(first, second, op, &mut cx)
                .unwrap_or_else(|e| panic!("{what} {op:?}: {}", e.name()))
                .body;
            let v = vol(&got);
            assert!(
                (v - want).abs() <= 1e-9 * want,
                "{what} {op:?}: volume {v}, want {want}"
            );
            assert_eq!(solid_regions(&got), regions, "{what} {op:?}");
            if regions > 1 {
                walled(what, &got, &mut cx);
            } else {
                let report = scx_check::check(&got, &mut cx, Scope::Full).unwrap();
                assert!(
                    report.is_clean() && report.class == Class::Solid,
                    "{what} {op:?}: {report:?}"
                );
            }
        }
    }
}

/// A sheet on part of the wall between two cells joins nothing: it has no material. The union,
/// in both orders, is the two cells with their wall whole, and so is the cut by the sheet.
#[test]
fn a_sheet_on_a_wall_between_two_regions_leaves_both() {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let halves = [0.0, 10.0].map(|x| {
        block(
            &at([x, 0.0, 0.0]),
            [10.0, 20.0, 20.0].map(Length::from_mm),
            &doc,
        )
        .unwrap()
        .body
    });
    let two = merge(&[&halves[0], &halves[1]], &mut cx)
        .unwrap()
        .cells(&mut cx)
        .unwrap()
        .done
        .body;
    // y and z in [5, 15] of the plane x = 10
    let mut draft = generate(Kind::QuadSheet, 0, 1).unwrap().draft;
    let onto = Affine::from_axes(
        Vec3::Y * 10.0,
        Vec3::Z * 10.0,
        Vec3::X * 10.0,
        Point3::new(10.0, 5.0, 5.0),
    );
    draft.transform(&onto, &doc).unwrap();
    let on_wall = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
    // the common part is the sheet itself, in the material on both its sides
    for (what, first, second) in [
        ("cells, sheet", &two, &on_wall),
        ("sheet, cells", &on_wall, &two),
    ] {
        let got = boolean(first, second, BooleanOp::Intersect, &mut cx)
            .unwrap_or_else(|e| panic!("common part of {what}: {}", e.name()))
            .body;
        assert_eq!(solid_regions(&got), 0, "common part of {what}");
        let area = area_of(got.faces());
        assert!(
            (area - 100.0).abs() <= 1e-7,
            "common part of {what}: {area}"
        );
    }
    for (what, first, second, op) in [
        ("cells, sheet", &two, &on_wall, BooleanOp::Union),
        ("sheet, cells", &on_wall, &two, BooleanOp::Union),
        ("cells less sheet", &two, &on_wall, BooleanOp::Subtract),
    ] {
        let got = boolean(first, second, op, &mut cx)
            .unwrap_or_else(|e| panic!("{what}: {}", e.name()))
            .body;
        let v = vol(&got);
        assert!((v - 8000.0).abs() <= 1e-9 * 8000.0, "{what}: volume {v}");
        assert_eq!(solid_regions(&got), 2, "{what}");
        let area = area_of_walls(&got);
        assert!((area - 400.0).abs() <= 1e-9 * 400.0, "{what}: wall {area}");
        walled(what, &got, &mut cx);
    }
}

/// The cells of `parts`, which touch: one body, each part a region of its own.
fn cells_of(parts: &[&Brep], cx: &mut Cx<'_>) -> Brep {
    let two = merge(parts, cx).unwrap().cells(cx).unwrap().done.body;
    assert_eq!(solid_regions(&two), parts.len());
    two
}

/// `a` and `b` by `how`: volume, solid regions and area of the walls between them, and the
/// full check, which finds nothing but those walls.
fn is(what: &str, [a, b]: [&Brep; 2], how: BooleanOp, want: (f64, usize, f64), cx: &mut Cx<'_>) {
    let got = boolean(a, b, how, cx)
        .unwrap_or_else(|e| panic!("{what} {how:?}: {e:?}"))
        .body;
    let (v, regions, walls) = (vol(&got), solid_regions(&got), area_of_walls(&got));
    assert!(
        (v - want.0).abs() <= 1e-8 * want.0 && regions == want.1 && (walls - want.2).abs() <= 1e-7,
        "{what} {how:?}: {v}, {regions} regions, walls {walls}; want {want:?}"
    );
    if want.2 > 0.0 {
        walled(what, &got, cx);
    } else {
        let report = scx_check::check(&got, cx, Scope::Full).unwrap();
        assert!(
            report.is_clean() && report.class == Class::Solid,
            "{what} {how:?}: {report:?}"
        );
    }
}

/// Two bodies of two cells whose walls lie on each other: the common part keeps one of them,
/// the union none (each cell of one lies face to face with the other's across it), and
/// neither cut has a face there.
#[test]
fn two_walls_on_each_other_are_one_in_the_common_part_and_none_in_the_union() {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let cell =
        |o: [f64; 3], size: [f64; 3]| block(&at(o), size.map(Length::from_mm), &doc).unwrap().body;
    let a = [0.0, 10.0].map(|x| cell([x, 0.0, 0.0], [10.0, 20.0, 20.0]));
    let a = cells_of(&[&a[0], &a[1]], &mut cx);
    // parted by the plane x = 10 too, 5 past the top of the first
    let b = [(4.0, 6.0), (10.0, 8.0)].map(|(x, w)| cell([x, 5.0, 5.0], [w, 10.0, 20.0]));
    let b = cells_of(&[&b[0], &b[1]], &mut cx);
    for pair in [[&a, &b], [&b, &a]] {
        is(
            "walls",
            pair,
            BooleanOp::Intersect,
            (2100.0, 2, 150.0),
            &mut cx,
        );
        is("walls", pair, BooleanOp::Union, (8700.0, 1, 0.0), &mut cx);
    }
    // the first less the second keeps the wall round the slot
    is(
        "walls",
        [&a, &b],
        BooleanOp::Subtract,
        (5900.0, 2, 250.0),
        &mut cx,
    );
    let got = boolean(&b, &a, BooleanOp::Subtract, &mut cx).unwrap().body;
    assert!((vol(&got) - 700.0).abs() <= 1e-6);
}

/// A shaft of radius 4 under a dome over the same circle, the flat disc between them a wall,
/// in two depths: on that one circle each body has two faces that lie on the other's, the disc
/// and the dome. The circle alone does not say which lies on which. The common part is the
/// shallow body with its disc, the deep less the shallow the rest of the shaft with no face at
/// the disc, the union the deep body in one.
#[test]
fn a_wall_and_a_dome_on_one_circle_each_lie_on_their_own() {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mm = Length::from_mm;
    let ball = sphere(&at([0.0, 0.0, -3.0]), mm(5.0), &doc).unwrap().body;
    let above = block(&at([-10.0, -10.0, 0.0]), [20.0; 3].map(mm), &doc)
        .unwrap()
        .body;
    let dome = boolean(&ball, &above, BooleanOp::Intersect, &mut cx)
        .unwrap()
        .body;
    let [shallow, deep] = [3.0, 7.0].map(|d| {
        let shaft = cylinder(&at([0.0, 0.0, -d]), mm(4.0), mm(d), &doc)
            .unwrap()
            .body;
        cells_of(&[&shaft, &dome], &mut cx)
    });
    let (disc, cap) = (16.0 * PI, 52.0 * PI / 3.0);
    for pair in [[&shallow, &deep], [&deep, &shallow]] {
        is(
            "domes",
            pair,
            BooleanOp::Intersect,
            (3.0 * disc + cap, 2, disc),
            &mut cx,
        );
        is(
            "domes",
            pair,
            BooleanOp::Union,
            (7.0 * disc + cap, 1, 0.0),
            &mut cx,
        );
    }
    is(
        "domes",
        [&deep, &shallow],
        BooleanOp::Subtract,
        (4.0 * disc, 1, 0.0),
        &mut cx,
    );
    // nothing of the shallow one is left, and no face
    if let Ok(got) = boolean(&shallow, &deep, BooleanOp::Subtract, &mut cx) {
        assert_eq!(got.body.faces().count(), 0);
    }
}
