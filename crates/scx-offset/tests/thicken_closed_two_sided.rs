// Written for solidcorex. Apache-2.0.
//! `thicken` of a closed sheet whose record parts the space it encloses from the outside (row
//! `PF11421`, `PF11450`): the faces of a solid with its material taken out, whole or stitched of single
//! faces. Each result is one solid round one cavity, held to its volume by hand and to the check.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;
use std::collections::BTreeSet;

use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, Event, NoTrace, Proofs, Scratch, Settings, Trace, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceSide, Origin};
use scx_check::{Class, Scope, check};
use scx_num::budget::Stop;
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::fmath::powi;
use scx_num::math::Affine;
use scx_num::vector3d::Vec3;
use scx_offset::{Join, OffsetError, OffsetUnsupported, SheetWhy, Thicken, thicken};
use scx_planar::Region;
use scx_stitch::{Want, stitch_within};
use scx_surface::{Plane, Surface};

use crate::blunt_end::with;
use crate::sc_b11::{
    at, block, circle, cut, cylinder, extrude_in, extrude_xy, frame, mm, p3, polygon, solid_shells,
    sphere, torus, vol, with_cx,
};

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// The faces of `b` with nothing behind them.
fn hollowed(b: &Brep) -> Brep {
    with_cx(|cx| {
        let mut d = b.edit();
        for r in b.regions().filter(|r| r.is_solid()) {
            d.region_mut(r.id()).unwrap().solid = false;
        }
        d.finish(cx.doc).unwrap().0
    })
}

fn both(w: f64) -> Thicken {
    Thicken::Both {
        out: mm(w),
        inside: mm(w),
    }
}

/// What is wrong with `sheet` thickened as `how` says, held to `right` within `tol`.
fn wrong(sheet: &Brep, how: Thicken, right: f64, tol: f64, proofs: Proofs) -> Option<String> {
    let made = match with(proofs, |cx| {
        thicken(sheet, how, Join::Extend, cx).map(|d| d.body)
    }) {
        Ok(made) => made,
        Err(e) => return Some(format!("{how:?} {proofs:?}: {e:.300?}")),
    };
    let report = with(proofs, |cx| check(&made, cx, Scope::Full).unwrap());
    let (got, faces, regions) = (vol(&made), made.faces().len(), made.regions().count());
    let good = report.is_clean()
        && report.class == Class::Solid
        && solid_shells(&made) == 2
        && regions == 3
        && faces == 2 * sheet.faces().len()
        && (got - right).abs() <= tol;
    (!good).then(|| {
        format!("{how:?} {proofs:?}: {got} for {right}, {faces} faces, {regions} regions, {report:.300?}")
    })
}

/// Each sheet by `w` each way, `volume(w)` the solid its faces enclose moved out by `w`.
fn three_ways(name: &str, sheet: &Brep, w: f64, tol: f64, volume: impl Fn(f64) -> f64) {
    let (out, own, inside) = (volume(w), volume(0.0), volume(-w));
    let mut found = Vec::new();
    for proofs in BOTH {
        for (how, right) in [
            (both(w), out - inside),
            (Thicken::Out(mm(w)), out - own),
            (Thicken::In(mm(w)), own - inside),
        ] {
            found.extend(wrong(sheet, how, right, tol, proofs));
        }
    }
    assert!(found.is_empty(), "{name}:\n{}", found.join("\n"));
}

pub(crate) const SIZE: [f64; 3] = [40.0, 30.0, 12.0];

pub(crate) fn block_moved(w: f64) -> f64 {
    SIZE.iter().map(|s| s + 2.0 * w).product()
}

#[test]
fn a_block_s_faces_thicken_to_a_block_round_a_cavity() {
    let sheet = hollowed(&block([0.0; 3], SIZE));
    three_ways("block", &sheet, 1.5, 1e-8, block_moved);
}

#[test]
fn faces_of_one_and_two_and_of_a_step_and_a_bore_do_so_too() {
    let (o, z) = ([0.0; 3], [0.0, 0.0, 1.0]);
    let ball = |w: f64| 4.0 / 3.0 * PI * powi(9.0 + w, 3);
    three_ways("ball", &hollowed(&sphere(o, 9.0)), 1.5, 1e-8, ball);
    let tube = |w: f64| 2.0 * PI * PI * 20.0 * powi(4.0 + w, 2);
    three_ways("tube", &hollowed(&torus(o, 20.0, 4.0)), 1.5, 1e-8, tube);
    let can = |w: f64| PI * powi(8.0 + w, 2) * (11.0 + 2.0 * w);
    three_ways("can", &hollowed(&cylinder(o, z, 8.0, 11.0)), 1.5, 1e-8, can);
    let step = extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, 10.0],
            [12.0, 10.0],
            [12.0, 25.0],
            [0.0, 25.0],
        ]),
        0.0,
        14.0,
    );
    let ell = |w: f64| {
        let t = 2.0 * w;
        ((30.0 + t) * (10.0 + t) + (12.0 + t) * 15.0) * (14.0 + t)
    };
    three_ways("step", &hollowed(&step), 1.5, 1e-8, ell);
    let [a, b, c] = SIZE;
    let outline = polygon(&[[0.0, 0.0], [a, 0.0], [a, b], [0.0, b]]);
    let hole = circle([20.0, 15.0], 5.0);
    let bored = extrude_in(&at(o), outline, vec![hole], 0.0, c);
    let washer = |w: f64| block_moved(w) - PI * powi(5.0 - w, 2) * (c + 2.0 * w);
    three_ways("bored", &hollowed(&bored), 1.5, 1e-8, washer);
}

/// A side of the block: a corner, two directions and the lengths along them, the axis the side is
/// square to and which way along it is out.
type Side = ([f64; 3], [f64; 3], [f64; 3], f64, f64, [f64; 3], f64);

/// Six rectangles `gap` short of every edge of the block, their normals out of it or into it.
pub(crate) fn six(gap: f64, out: bool) -> Vec<Brep> {
    let [a, b, c] = SIZE;
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let sides = [
        ([gap, 0.0, gap], x, z, a, c, y, -1.0),
        ([gap, b, gap], z, x, c, a, y, 1.0),
        ([0.0, gap, gap], z, y, c, b, x, -1.0),
        ([a, gap, gap], y, z, b, c, x, 1.0),
        ([gap, gap, 0.0], y, x, b, a, z, -1.0),
        ([gap, gap, c], x, y, a, b, z, 1.0),
    ];
    let rect = |side: Side| {
        let (at, u, v, l, m, n, s) = side;
        // a normal turned about runs through the same rectangle with its sides swapped
        let (u, l, m) = if out { (u, l, m) } else { (v, m, l) };
        let n = n.map(|q| if out { q * s } else { -q * s });
        let (l, m) = (l - 2.0 * gap, m - 2.0 * gap);
        with_cx(|cx| {
            let r = Region::new(
                polygon(&[[0.0, 0.0], [l, 0.0], [l, m], [0.0, m]]),
                vec![],
                cx.doc.resolution(),
            )
            .unwrap();
            scx_make::sheet(&[r], &frame(at, n, u), cx).unwrap().body
        })
    };
    sides.map(rect).into()
}

pub(crate) fn stitched(faces: &[Brep], within: f64) -> Brep {
    let refs: Vec<&Brep> = faces.iter().collect();
    with_cx(|cx| stitch_within(&refs, mm(within), Want::Closed, cx))
        .unwrap()
        .done
        .body
}

/// Which way the faces of a closed sheet look, told by the record.
fn fronts_out(b: &Brep) -> bool {
    let f = b.faces().next().unwrap();
    f.shell(FaceSide::Front).region().is_outside()
}

#[test]
fn a_sheet_stitched_across_small_gaps_thickens_so_too() {
    let sheet = hollowed(&stitched(&six(1e-4, true), 2e-4));
    assert!(fronts_out(&sheet));
    // the faces' planes are the block's own, whatever the gap
    three_ways("stitched", &sheet, 1.5, 1e-6, block_moved);
}

#[test]
fn out_is_the_outside_whichever_way_the_faces_look() {
    let sheet = hollowed(&stitched(&six(0.0, false), 1e-5));
    three_ways("inward", &sheet, 1.5, 1e-8, block_moved);
    for (at, right) in [
        ([20.0, 15.0, 6.0], block_moved(0.0) - block_moved(-1.5)),
        ([20.0, 15.0, 90.0], block_moved(1.5) - block_moved(0.0)),
    ] {
        let how = Thicken::Toward {
            point: p3(at),
            thickness: mm(1.5),
        };
        assert_eq!(wrong(&sheet, how, right, 1e-8, Proofs::Sample), None);
    }
}

/// A closed sheet has the outside from its record, so a face that looks in is no matter: the wall
/// of a bore cut by a Boolean looks into the material.
fn bored(r: f64, floor: f64) -> Brep {
    let bore = cylinder(
        [20.0, 15.0, floor],
        [0.0, 0.0, 1.0],
        r,
        SIZE[2] + 1.0 - floor,
    );
    cut(&block([0.0; 3], SIZE), &bore)
}

/// The block moved out by `w`, less its bore.
fn bored_moved(r: f64, floor: Option<f64>) -> impl Fn(f64) -> f64 {
    move |w| {
        let deep = floor.map_or(SIZE[2] + 2.0 * w, |z| SIZE[2] - z);
        block_moved(w) - PI * powi(r - w, 2) * deep
    }
}

/// How many faces of `b` look to its outside, and how many to what it encloses.
fn looks(b: &Brep) -> [usize; 2] {
    let out = b
        .faces()
        .filter(|f| f.shell(FaceSide::Front).region().is_outside())
        .count();
    [out, b.faces().len() - out]
}

#[test]
fn a_bore_cut_by_a_boolean_thickens_with_the_block_round_it() {
    let through = hollowed(&bored(5.0, -1.0));
    assert_eq!(looks(&through), [6, 1]);
    let blind = hollowed(&bored(5.0, 6.0));
    for w in [0.1, 1.5, 4.9] {
        three_ways("through", &through, w, 1e-7, bored_moved(5.0, None));
    }
    for w in [0.1, 1.5, 2.9] {
        three_ways("blind", &blind, w, 1e-7, bored_moved(5.0, Some(6.0)));
    }
}

/// The wall as two faces, parted along two lines of the cylinder.
#[test]
fn a_bore_in_two_halves_does_so_too() {
    let sheet = hollowed(&bored_in_halves());
    assert_eq!(looks(&sheet), [6, 2]);
    three_ways("halves", &sheet, 1.5, 1e-7, bored_moved(5.0, None));
}

/// Out is the outside for a block whatever its faces' surfaces are: mirrored, they all look in.
#[test]
fn out_is_the_outside_of_a_mirrored_block() {
    let mirrored = with_cx(|cx| {
        let mut d = bored(5.0, -1.0).edit();
        let m = Affine::reflection(p3([0.0; 3]), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        d.transform(&m, cx.doc).unwrap();
        d.finish(cx.doc).unwrap().0
    });
    let sheet = hollowed(&mirrored);
    three_ways("mirrored", &sheet, 1.5, 1e-7, bored_moved(5.0, None));
}

/// What is wrong with `sheet` thickened as `how` says where its walls run into each other, so that the
/// cavity is not the sheet's faces moved: the volume, the check and the empty regions alone.
fn wrong_volume(sheet: &Brep, how: Thicken, right: f64, voids: usize) -> Option<String> {
    BOTH.into_iter().find_map(|proofs| {
        let made = with(proofs, |cx| {
            thicken(sheet, how, Join::Extend, cx).map(|d| d.body)
        });
        let Ok(made) = made else {
            return Some(format!("{how:?} {proofs:?}: {made:.300?}"));
        };
        let clean = with(proofs, |cx| check(&made, cx, Scope::Full).unwrap()).is_clean();
        let (got, regions) = (vol(&made), made.regions().count());
        let good = clean && regions == 2 + voids && (got - right).abs() < 1e-6;
        (!good).then(|| format!("{how:?} {proofs:?}: {got} for {right}, {regions} regions"))
    })
}

/// The block with a slot 10 wide and 6 deep right across it.
fn slotted() -> Brep {
    cut(
        &block([0.0; 3], SIZE),
        &block([15.0, -1.0, 6.0], [10.0, 32.0, 7.0]),
    )
}

/// Its volume moved out by `w`, the slot closed past half its width and through past its floor.
fn slotted_moved(w: f64) -> f64 {
    let wide = (10.0 - 2.0 * w).max(0.0);
    let floor = (6.0 + w).max(-w);
    block_moved(w) - wide * (SIZE[1] + 2.0 * w) * (SIZE[2] + w - floor)
}

/// A slot right across the block, 10 wide and 6 deep: inward it parts the cavity where the wall
/// passes the floor under it, and outward it closes past half its width, which uses its floor and
/// sides up while the cavity still goes round where they were.
#[test]
fn a_slot_that_parts_the_cavity_or_closes_is_right() {
    let sheet = hollowed(&slotted());
    let volume = slotted_moved;
    let (own, cavity) = (volume(0.0), volume(-4.0));
    for (how, right, voids) in [
        (Thicken::In(mm(4.0)), own - cavity, 2),
        (both(4.0), volume(4.0) - cavity, 2),
        (Thicken::Out(mm(5.5)), volume(5.5) - own, 1),
        (
            Thicken::Both {
                out: mm(5.5),
                inside: mm(4.0),
            },
            volume(5.5) - cavity,
            2,
        ),
    ] {
        assert_eq!(wrong_volume(&sheet, how, right, voids), None);
    }
}

/// The block with a bore whose wall is cut into two halves along the planes through its axis.
fn bored_in_halves() -> Brep {
    let body = bored(5.0, -1.0);
    let wall = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let cut = Surface::Plane(Plane::new(frame(
        [0.0, 15.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
    )));
    let halves = with_cx(|cx| split_faces(&body, &[wall], &[Tool::Surface(&cut)], cx).unwrap());
    halves.body
}

/// Every vertex of `body` stands on its faces' surfaces, to a hundredth of the resolution.
fn corners_stand(body: &Brep) -> Option<String> {
    let on = |f: scx_brep::Face<'_>, p| match f.surface() {
        Surface::Plane(s) => s.invert(p, None).foot().distance,
        Surface::Cylinder(s) => s.invert(p, None).foot().distance,
        s => panic!("{s:?}"),
    };
    body.faces().find_map(|f| {
        let ends = f.uses().flat_map(|u| u.edge().ends());
        let off = ends.map(|v| body.vertex(v).unwrap().point());
        off.map(|p| (p, on(f, p)))
            .find(|&(_, d)| d > 1e-7)
            .map(|(p, d)| format!("{:?} at {p:?} off by {d:e}", f.id()))
    })
}

/// Walls of the resolution to a few times it, alike and unlike: whole block, bore, and bore in two
/// halves. The halves' corners were left on the old faces by a move of the resolution, as near the
/// new ones as that, so that the cavity and the outside touched there.
#[test]
fn walls_near_the_resolution_stand_where_they_should() {
    let bodies = [
        ("block", block([0.0; 3], SIZE)),
        ("bore", bored(5.0, -1.0)),
        ("halves", bored_in_halves()),
    ];
    for (name, body) in &bodies {
        let sheet = hollowed(body);
        let moved = bored_moved(5.0, None);
        let volume = |w: f64| {
            if *name == "block" {
                block_moved(w)
            } else {
                moved(w)
            }
        };
        for (out, inside) in [
            (1e-5, 1e-5),
            (1e-5, 2e-5),
            (2e-5, 1e-5),
            (1.5, 1e-5),
            (1.5, 5e-6),
            (5e-6, 1.5),
        ] {
            let how = Thicken::Both {
                out: mm(out),
                inside: mm(inside),
            };
            let at = format!("{name}, {out} out and {inside} in");
            assert_eq!(
                wrong_volume(&sheet, how, volume(out) - volume(-inside), 1),
                None,
                "{at}"
            );
            let made = with_cx(|cx| thicken(&sheet, how, Join::Extend, cx)).unwrap();
            assert_eq!(corners_stand(&made.body), None, "{at}");
        }
    }
    // the slot closes outward, and the cavity keeps it
    let slot = hollowed(&slotted());
    let how = Thicken::Both {
        out: mm(5.5),
        inside: mm(5e-6),
    };
    let right = slotted_moved(5.5) - slotted_moved(-5e-6);
    assert_eq!(wrong_volume(&slot, how, right, 1), None);
}

/// A bore as far from a side as twice the wall: grown inward its wall touches the side's along a line,
/// which bounds no solid. So it is said of the stored cylinder and planes, and of their nets, where
/// the two loops of the block's ends touch as the arc and the line do.
#[test]
fn a_bore_whose_wall_touches_a_sides_is_refused_on_nets_too() {
    let bore = cylinder([20.0, 7.0, -1.0], [0.0, 0.0, 1.0], 5.0, SIZE[2] + 2.0);
    let body = cut(&block([0.0; 3], SIZE), &bore);
    let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    for (body, nets) in [(&body, false), (&twin, true)] {
        let sheet = hollowed(body);
        for proofs in BOTH {
            let mut settings = Settings::new().with_proofs(proofs);
            settings.disable_geometry_promotion = nets;
            for (w, touch) in [(1.0, true), (0.9, false)] {
                let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let made = thicken(&sheet, Thicken::In(mm(w)), Join::Extend, &mut cx);
                let said = matches!(made, Err(OffsetError::WallsTouch { .. }));
                assert_eq!(
                    said,
                    touch,
                    "nets {nets} {proofs:?} {w}: {:.300?}",
                    made.err()
                );
            }
        }
    }
}

/// `how` of `sheet` on `limit` units, heard by `trace`: its volume and work.
fn on_a_limit(
    sheet: &Brep,
    how: Thicken,
    limit: u64,
    stop: &Stop,
    trace: &dyn Trace,
) -> Result<(f64, u64), OffsetError> {
    let (doc, mut scratch) = (Document::default(), Scratch::new());
    let settings = Settings::new().with_budget(limit);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, trace);
    let done = thicken(sheet, how, Join::Extend, &mut cx)?;
    assert_eq!(scratch.charged(), done.report.work, "{how:?}: told once");
    Ok((vol(&done.body), done.report.work))
}

/// The steps of one thicken share one allowance: a slot across the block, 4 each way, whose cavity
/// parts in two. What either way alone takes, and one unit less than both together, does not do for
/// both; and a side told by a point is paid for.
#[test]
fn the_steps_of_a_thicken_draw_on_one_allowance() {
    let sheet = hollowed(&slotted());
    let run = |how, limit| on_a_limit(&sheet, how, limit, &Stop::new(), &NoTrace);
    let whole = u64::MAX;
    let (out, inside) = (Thicken::Out(mm(4.0)), Thicken::In(mm(4.0)));
    let [(_, a), (_, b), (_, all)] = [out, inside, both(4.0)].map(|how| run(how, whole).unwrap());
    assert!(all > a.max(b), "{all} {a} {b}");
    for limit in [a.max(b), all - 1] {
        assert!(
            run(out, limit).is_ok() && run(inside, limit).is_ok(),
            "{limit}"
        );
        let short = run(both(4.0), limit);
        assert!(
            matches!(&short, Err(e) if e.kind() == ErrorKind::Exhausted),
            "{limit}: {short:?}"
        );
    }
    // in the floor under the slot, and in the slot, which is outside
    for (at, plain) in [([20.0, 15.0, 3.0], b), ([20.0, 15.0, 9.0], a)] {
        let toward = Thicken::Toward {
            point: p3(at),
            thickness: mm(4.0),
        };
        let (_, work) = run(toward, whole).unwrap();
        assert!(work > plain, "{work} {plain}");
        let short = run(toward, work - 1);
        assert!(
            matches!(&short, Err(e) if e.kind() == ErrorKind::Exhausted),
            "{short:?}"
        );
    }
}

/// A stop set after the solid has grown, and one set after the cavity is made, is heard.
#[test]
fn a_late_stop_ends_a_thicken_both_ways() {
    struct StopAt<'a>(&'a Stop, &'static str);
    impl Trace for StopAt<'_> {
        fn event(&self, event: Event) {
            if event == Event::Phase(self.1) {
                self.0.set();
            }
        }
    }
    let sheet = hollowed(&slotted());
    for inside in [4.0, 1e-5] {
        for phase in ["closed sheet: hollow", "closed sheet: rooms"] {
            let how = Thicken::Both {
                out: mm(4.0),
                inside: mm(inside),
            };
            let stop = Stop::new();
            let made = on_a_limit(&sheet, how, u64::MAX, &stop, &StopAt(&stop, phase));
            assert!(stop.is_set(), "{phase}");
            assert!(
                matches!(&made, Err(e) if e.kind() == ErrorKind::Cancelled),
                "{phase}: {made:?}"
            );
        }
    }
}

/// Two bores of radius 5 that cross at right angles take two cylinders less the body they share,
/// `16 r^3 / 3`.
#[test]
fn crossing_bores_thicken_round_their_crossing() {
    let along = cylinder([-1.0, 15.0, 10.0], [1.0, 0.0, 0.0], 5.0, 42.0);
    let across = cylinder([20.0, -1.0, 10.0], [0.0, 1.0, 0.0], 5.0, 32.0);
    let body = cut(&cut(&block([0.0; 3], [40.0, 30.0, 20.0]), &along), &across);
    let sheet = hollowed(&body);
    let volume = |w: f64| {
        let r = 5.0 - w;
        let sides = [40.0, 30.0, 20.0].map(|s| s + 2.0 * w);
        sides.iter().product::<f64>() - PI * r * r * (sides[0] + sides[1]) + 16.0 / 3.0 * powi(r, 3)
    };
    for (how, right) in [
        (Thicken::Out(mm(1.0)), volume(1.0) - volume(0.0)),
        (Thicken::In(mm(1.0)), volume(0.0) - volume(-1.0)),
        (both(1.0), volume(1.0) - volume(-1.0)),
    ] {
        assert_eq!(wrong_volume(&sheet, how, right, 1), None);
    }
}

/// Whether a report says that a pair of faces was left open.
fn tells_open(warnings: &[Warning]) -> bool {
    warnings.iter().any(|w| {
        let (WarningKind::Sampled { owed } | WarningKind::Decided { owed }) = w.kind else {
            return false;
        };
        owed == Owed::EditPairs
    })
}

/// Bores of radius 5 and 4 that cross, each way by 0.1 and both by 1: whether two walls meet that the
/// search cannot tell is said in the report, and a wall whose pairs are all told says nothing of it.
#[test]
fn a_pair_of_walls_left_open_is_told() {
    let along = cylinder([-1.0, 15.0, 10.0], [1.0, 0.0, 0.0], 5.0, 42.0);
    let across = cylinder([20.0, -1.0, 10.0], [0.0, 1.0, 0.0], 4.0, 32.0);
    let body = cut(&cut(&block([0.0; 3], [40.0, 30.0, 20.0]), &along), &across);
    let sheet = hollowed(&body);
    for proofs in BOTH {
        for how in [
            Thicken::Out(mm(0.1)),
            Thicken::In(mm(0.1)),
            both(0.1),
            both(1.0),
        ] {
            let made = with(proofs, |cx| thicken(&sheet, how, Join::Extend, cx).unwrap());
            let told = tells_open(&made.report.warnings);
            // (the check that proves: by samples it settles the pair too)
            let checked = with(Proofs::Prove, |cx| {
                check(&made.body, cx, Scope::Full).unwrap()
            });
            assert!(
                checked.list.is_empty(),
                "{proofs:?} {how:?}: {:?}",
                checked.list
            );
            let open = !checked.undecided.is_empty();
            assert_eq!(told, open, "{proofs:?} {how:?}: {:?}", checked.undecided);
        }
    }
    // two walls 2e-5 apart round a slot 14 deep, whose search takes minutes: the body does not wait for it
    let slot = hollowed(&cut(
        &block([0.0; 3], [40.0, 30.0, 20.0]),
        &block([15.0, -1.0, 6.0], [10.0, 32.0, 15.0]),
    ));
    let volume = |w: f64| {
        let wide = 30.0 + 2.0 * w;
        wide * ((40.0 + 2.0 * w) * (20.0 + 2.0 * w) - (10.0 - 2.0 * w) * 14.0)
    };
    for (w, open) in [(1e-5, true), (0.1, false)] {
        let made = with_cx(|cx| thicken(&slot, both(w), Join::Extend, cx)).unwrap();
        let right = volume(w) - volume(-w);
        assert!((vol(&made.body) - right).abs() < 1e-6, "{w}");
        assert_eq!(tells_open(&made.report.warnings), open, "{w}");
    }
}

/// The faces that stay keep their ids, grown both ways the outer ones do, and every wall of the cavity
/// or outside of them is the offset of the sheet's face it stands for.
#[test]
fn every_wall_is_named_after_the_face_it_grew_from() {
    let sheet = hollowed(&bored(5.0, -1.0));
    let slot = hollowed(&slotted());
    let closing = Thicken::Both {
        out: mm(5.5),
        inside: mm(1.5),
    };
    for (sheet, how) in [
        (&sheet, Thicken::Out(mm(1.5))),
        (&sheet, Thicken::In(mm(1.5))),
        (&sheet, both(1.5)),
        (&slot, closing),
    ] {
        let done = with_cx(|cx| thicken(sheet, how, Join::Extend, cx)).unwrap();
        let sides = [FaceSide::Front, FaceSide::Back];
        let mut named = BTreeSet::new();
        for f in done.body.faces().filter(|f| sheet.face(f.id()).is_none()) {
            let from = done.changes.faces.origins(f.id()).unwrap();
            for o in from {
                // an outer face the growing made again is the sheet's face, moved
                let outer = sides.iter().any(|&s| f.shell(s).region().is_outside());
                let g = match *o {
                    Origin::Offset(Entity::Face(g)) => g,
                    Origin::Face(g) if outer => g,
                    _ => panic!("{how:?}: {:?} from {o:?}", f.id()),
                };
                assert!(sheet.face(g).is_some());
                named.insert(g);
            }
        }
        assert_eq!(named.len(), sheet.faces().len(), "{how:?}");
    }
}

#[test]
fn a_bore_with_no_room_for_the_wall_is_refused_by_that_name() {
    let sheet = hollowed(&bored(5.0, -1.0));
    for how in [Thicken::In(mm(6.0)), Thicken::In(mm(20.0)), both(20.0)] {
        let e = refusal(&sheet, how, Join::Extend, Proofs::Sample);
        assert!(
            matches!(e, OffsetError::NoRoom { .. } | OffsetError::Faces(_)),
            "{how:?}: {e:?}"
        );
    }
}

/// A thickened closed sheet with its own material taken out is two closed sheets, one in the
/// other. The first face by id is one of the inner sheet's or of the outer one's, by which layer
/// the thicken kept.
#[test]
fn one_closed_sheet_in_another_is_two_pieces() {
    let sheet = hollowed(&block([0.0; 3], SIZE));
    for (kept, outer_first) in [(Thicken::Out(mm(1.5)), false), (Thicken::In(mm(1.5)), true)] {
        let made = with_cx(|cx| thicken(&sheet, kept, Join::Extend, cx)).unwrap();
        let nested = hollowed(&made.body);
        let first = nested.faces().next().unwrap();
        let sides = [FaceSide::Front, FaceSide::Back];
        let beside_outside = sides.map(|s| first.shell(s).region().is_outside());
        assert_eq!(beside_outside.contains(&true), outer_first);
        for how in [
            Thicken::Out(mm(1.5)),
            Thicken::In(mm(1.5)),
            Thicken::In(mm(20.0)),
            both(20.0),
        ] {
            for proofs in BOTH {
                let e = refusal(&nested, how, Join::Extend, proofs);
                assert!(
                    matches!(
                        e,
                        OffsetError::Unsupported(OffsetUnsupported::Sheet(SheetWhy::Pieces {
                            count: 2
                        }))
                    ),
                    "{kept:?}, then {how:?} {proofs:?}: {e:?}"
                );
            }
        }
    }
}

fn refusal(sheet: &Brep, how: Thicken, join: Join, proofs: Proofs) -> OffsetError {
    with(proofs, |cx| thicken(sheet, how, join, cx).map(|d| d.body)).unwrap_err()
}

#[test]
fn a_wall_the_inside_has_no_room_for_is_refused_by_that_name() {
    for sheet in [
        hollowed(&block([0.0; 3], SIZE)),
        hollowed(&sphere([0.0; 3], 6.0)),
    ] {
        for proofs in BOTH {
            for w in [6.0, 6.5, 9.0] {
                for how in [Thicken::In(mm(w)), both(w)] {
                    let e = refusal(&sheet, how, Join::Extend, proofs);
                    assert!(
                        matches!(
                            e,
                            OffsetError::NoRoom { .. } | OffsetError::WallTooThin { .. }
                        ),
                        "{how:?} {proofs:?}: {e:?}"
                    );
                }
            }
        }
    }
    // and the last that has it is built
    let sheet = hollowed(&block([0.0; 3], SIZE));
    let right = block_moved(0.0) - block_moved(-5.99);
    let made = wrong(&sheet, Thicken::In(mm(5.99)), right, 1e-8, Proofs::Prove);
    assert_eq!(made, None);
}

#[test]
fn other_sheets_keep_their_answers() {
    let sheet = hollowed(&block([0.0; 3], SIZE));
    let e = refusal(&sheet, Thicken::Out(mm(1.5)), Join::Round, Proofs::Sample);
    assert!(matches!(
        e,
        OffsetError::Unsupported(OffsetUnsupported::Join { .. })
    ));
    // a wall thinner than the resolution is no wall, closed sheet or open
    let faces = six(0.0, true);
    for b in [&sheet, &faces[0]] {
        let e = refusal(b, Thicken::Out(mm(1e-6)), Join::Extend, Proofs::Sample);
        assert!(matches!(e, OffsetError::Thickness { .. }), "{e:?}");
        assert_eq!(e.kind(), ErrorKind::Refused);
    }
    // a sheet with a face missing is one solid with one shell
    let open = stitched(&faces[..5], 1e-5);
    let made = with_cx(|cx| thicken(&open, Thicken::Out(mm(1.5)), Join::Extend, cx))
        .unwrap()
        .body;
    assert_eq!(solid_shells(&made), 1);
    // the box's five walls outside, the top left open: the outer block to the rim less the inner
    let [a, b, c] = SIZE;
    let right = (a + 3.0) * (b + 3.0) * (c + 1.5) - a * b * c;
    assert!((vol(&made) - right).abs() < 1e-8, "{}", vol(&made));
    // a closed sheet beside a loose face is two pieces
    let mut more = faces;
    more.push(with_cx(|cx| {
        let r = Region::new(
            polygon(&[[0.0, 0.0], [5.0, 0.0], [5.0, 5.0], [0.0, 5.0]]),
            vec![],
            cx.doc.resolution(),
        )
        .unwrap();
        let f = frame([100.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        scx_make::sheet(&[r], &f, cx).unwrap().body
    }));
    let two = hollowed(&stitched(&more, 1e-5));
    let e = refusal(&two, Thicken::Out(mm(1.5)), Join::Extend, Proofs::Sample);
    assert!(
        matches!(
            e,
            OffsetError::Unsupported(OffsetUnsupported::Sheet(SheetWhy::Pieces { count: 2 }))
        ),
        "{e:?}"
    );
}
