// Written for solidcorex. Apache-2.0.
//! `thicken` of a sheet with an edge of three or more faces, a floor with a rib on it (row
//! `PF7243`): one solid, the material joined once. Every volume is by hand, every body holds to
//! the full check under both proofs, and every face of it names the sheet's face or edge it came
//! from. Floors are 40 x 30 with the shared edge along y, ribs 20 high, walls 1 to each side,
//! where a case does not say otherwise.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, Done, Mm, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId, Origin};
use scx_check::{Class, Scope, check};
use scx_make::Bound;
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{asin, cos, sin};
use scx_num::frame::Sense;
use scx_num::vector3d::Vec3;
use scx_offset::{
    Join, OffsetError, OffsetUnsupported, SharedWhy, SheetWhy, Thicken, Thickened, thicken,
};
use scx_planar::Region;
use scx_stitch::{Want, stitch};
use scx_surface::{Cylinder, Surface};

use crate::blunt_end::with;
use crate::sc_b11::{frame, mm, polygon, solid_shells, vol, with_cx};

pub const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// The rectangle with a corner at `at` and the sides `u` and `v`, square to each other.
pub fn rect(at: [f64; 3], u: [f64; 3], v: [f64; 3]) -> Brep {
    let [a, b] = [u, v].map(|[x, y, z]| Vec3::new(x, y, z));
    let (l, m, n) = (a.length(), b.length(), a.cross(b));
    with_cx(|cx| {
        let outline = polygon(&[[0.0, 0.0], [l, 0.0], [l, m], [0.0, m]]);
        let r = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        let on = frame(at, [n.x, n.y, n.z], u);
        scx_make::sheet(&[r], &on, cx).unwrap().body
    })
}

/// Part of the cylinder of radius `r` about the line at `at` along `axis`, from the angle `a` to
/// `b` from `x`, `long` along the axis. Whole quarter turns only: the surface's parameter is the
/// arc's length there, and not quite between them.
pub fn arc(at: [f64; 3], axis: [f64; 3], x: [f64; 3], r: f64, [a, b]: [f64; 2], long: f64) -> Brep {
    let on = frame(at, axis, x);
    let s = Surface::Cylinder(Cylinder::new(on, mm(r), Sense::Forward).unwrap());
    let over = Bound::Box(Extent2d::from_bounds(a * r, 0.0, b * r, long).unwrap());
    with_cx(|cx| scx_make::face(&s, &over, cx).unwrap().body)
}

pub fn stitched(faces: &[Brep]) -> Brep {
    let refs: Vec<&Brep> = faces.iter().collect();
    with_cx(|cx| stitch(&refs, Want::Sheets, cx))
        .unwrap()
        .done
        .body
}

/// The floor's halves beside the shared edge at x = 0.
fn floor() -> Vec<Brep> {
    floor_past(20.0)
}

/// The same with `past` of the floor beyond the edge, 40 in all.
fn floor_past(past: f64) -> Vec<Brep> {
    let y = [0.0, 30.0, 0.0];
    vec![
        rect([past - 40.0, 0.0, 0.0], [40.0 - past, 0.0, 0.0], y),
        rect([0.0; 3], [past, 0.0, 0.0], y),
    ]
}

/// A flat rib on the shared edge, `high` along the direction at `lean` degrees from upright.
fn rib(high: f64, lean: f64) -> Brep {
    let a = lean.to_radians();
    let up = [high * sin(a), 0.0, high * cos(a)];
    rect([0.0; 3], [0.0, 30.0, 0.0], up)
}

fn tee(high: f64, lean: f64) -> Brep {
    let mut all = floor();
    all.push(rib(high, lean));
    stitched(&all)
}

pub fn both(w: f64) -> Thicken {
    Thicken::Both {
        out: mm(w),
        inside: mm(w),
    }
}

pub fn made(sheet: &Brep, how: Thicken, proofs: Proofs) -> Result<Done<Thickened>, OffsetError> {
    with(proofs, |cx| thicken(sheet, how, Join::Extend, cx))
}

/// The faces of the body that name no face or edge of the sheet.
pub fn nameless(sheet: &Brep, done: &Done<Thickened>) -> Vec<FaceId> {
    let known = |o: &Origin| match *o {
        Origin::Face(f) | Origin::Offset(Entity::Face(f)) => sheet.face(f).is_some(),
        Origin::Edge(e) => sheet.edge(e).is_some(),
        _ => false,
    };
    done.body
        .faces()
        .map(scx_brep::Face::id)
        .filter(|&f| match done.changes.faces.origins(f) {
            Some(o) => !o.iter().all(known),
            None => sheet.face(f).is_none(),
        })
        .collect()
}

/// The faces said to lie wholly inside the wall.
fn inside(done: &Done<Thickened>) -> Vec<FaceId> {
    let said = done.report.warnings.iter().filter_map(|w| match w.kind {
        WarningKind::PartInsideWall { reach } => {
            assert_eq!(reach, Mm::new(1.0));
            match w.entity {
                Entity::Face(f) => Some(f),
                other => panic!("{other:?}"),
            }
        }
        _ => None,
    });
    said.collect()
}

/// What is wrong with `sheet` thickened by 1 to each side, held to `right` mm3 and `faces`.
fn wrong(name: &str, sheet: &Brep, right: f64, faces: usize) -> Vec<String> {
    let many = sheet.edges().filter(|e| e.fins().len() > 2).count();
    assert!(many > 0, "{name}: no edge of three faces");
    let mut found = Vec::new();
    for proofs in BOTH {
        let done = match made(sheet, both(1.0), proofs) {
            Ok(done) => done,
            Err(e) => {
                found.push(format!("{name} {proofs:?}: {e:.400?}"));
                continue;
            }
        };
        let b = &done.body;
        let report = with(proofs, |cx| check(b, cx, Scope::Full).unwrap());
        let got = vol(b);
        let unnamed = nameless(sheet, &done);
        let good = report.is_clean()
            && report.class == Class::Solid
            && b.regions().count() == 2
            && solid_shells(b) == 1
            && b.faces().len() == faces
            && (got - right).abs() <= 1e-7
            && unnamed.is_empty();
        if !good {
            found.push(format!(
                "{name} {proofs:?}: {got} for {right}, {} faces for {faces}, {} regions, nameless {unnamed:?}, {report:.300?}",
                b.faces().len(),
                b.regions().count(),
            ));
        }
    }
    found
}

fn right(cases: &[(&str, Brep, f64, usize)]) {
    let found: Vec<String> = cases
        .iter()
        .flat_map(|(name, sheet, volume, faces)| wrong(name, sheet, *volume, *faces))
        .collect();
    assert!(found.is_empty(), "\n{}", found.join("\n"));
}

/// The area under the circle of radius `r` over [-1, 1], from its centre's height.
fn under(r: f64) -> f64 {
    (r * r - 1.0).sqrt() + r * r * asin(1.0 / r)
}

#[test]
fn a_floor_and_its_rib_are_one_piece() {
    // above the floor's half the rib is 19 high, or cut slanted by the floor's top
    let lean = |deg: f64| 2400.0 + 60.0 * (20.0 - 1.0 / cos(deg.to_radians()));
    // its lower side stays in the floor: a triangle of it stands out
    let (up, along) = (cos(88f64.to_radians()), sin(88f64.to_radians()));
    let from = (1.0 - 15.0 * up) / along;
    let nearly_flat = 2400.0 + 30.0 * along / (2.0 * up) * (1.0 - from) * (1.0 - from);
    let above = webs();
    // 20 long, 5 short of the floor's border at each end: the joint is cut in three there
    let mut short = floor();
    short.push(rect([0.0, 5.0, 0.0], [0.0, 20.0, 0.0], [0.0, 0.0, 20.0]));
    right(&[
        ("upright", tee(20.0, 0.0), 3540.0, 11),
        ("leaning 20", tee(20.0, 20.0), lean(20.0), 11),
        ("leaning 88", tee(15.0, 88.0), nearly_flat, 10),
        ("leaning 70", tee(20.0, 70.0), lean(70.0), 11),
        ("webs above and below", above, 4680.0, 14),
        ("ending inside the floor", stitched(&short), 3160.0, 13),
    ]);
}

fn webs() -> Brep {
    let mut all = floor();
    all.push(rib(20.0, 0.0));
    all.push(rib(-20.0, 0.0));
    stitched(&all)
}

#[test]
fn the_faces_order_and_sides_change_nothing() {
    let y = [0.0, 30.0, 0.0];
    let turned = rect([0.0; 3], [0.0, 0.0, 20.0], y);
    let mut found = Vec::new();
    for order in [[0, 1, 2], [2, 1, 0], [1, 2, 0]] {
        let mut all = floor();
        all.push(turned.clone());
        let sheet = stitched(&order.map(|i| all[i].clone()));
        found.extend(wrong(&format!("{order:?}"), &sheet, 3540.0, 11));
    }
    assert!(found.is_empty(), "\n{}", found.join("\n"));
}

#[test]
fn ribs_that_cross_are_joined_once() {
    // four quarters of a floor, and four halves of two ribs
    let (x, y, z) = ([20.0, 0.0, 0.0], [0.0, 15.0, 0.0], [0.0, 0.0, 20.0]);
    let mut plus = vec![
        rect([0.0; 3], x, z),
        rect([-20.0, 0.0, 0.0], x, z),
        rect([0.0; 3], y, z),
        rect([0.0, -15.0, 0.0], y, z),
    ];
    for (a, b) in [(0.0, 0.0), (-20.0, 0.0), (0.0, -15.0), (-20.0, -15.0)] {
        plus.push(rect([a, b, 0.0], x, y));
    }
    // two sheets 40 wide through one line, no floor: 160 less what they share
    let slanted = |deg: f64| {
        let half = |a: f64| {
            let a = a.to_radians();
            rect(
                [0.0; 3],
                [0.0, 30.0, 0.0],
                [20.0 * cos(a), 0.0, 20.0 * sin(a)],
            )
        };
        stitched(&[half(0.0), half(180.0), half(deg), half(deg + 180.0)])
    };
    let share = |deg: f64| 30.0 * (160.0 - 4.0 / sin(deg.to_radians()));
    right(&[
        ("plus on a floor", stitched(&plus), 4984.0, 21),
        ("cross at 60", slanted(60.0), share(60.0), 14),
        ("cross at 25", slanted(25.0), share(25.0), 14),
    ]);
}

#[test]
fn a_rib_between_a_floor_and_a_wall_is_flush_with_both() {
    // the wall stands at the floor's end, as high as the rib is; floor and wall meet in a mitre
    let (h, z) = ([0.0, 15.0, 0.0], [0.0, 0.0, 20.0]);
    let sheet = stitched(&[
        rect([-20.0, 0.0, 0.0], [40.0, 0.0, 0.0], h),
        rect([-20.0, -15.0, 0.0], [40.0, 0.0, 0.0], h),
        rect([20.0, 0.0, 0.0], h, z),
        rect([20.0, -15.0, 0.0], h, z),
        rect([-20.0, 0.0, 0.0], [40.0, 0.0, 0.0], z),
    ]);
    right(&[("gusset", sheet, 5082.0, 14)]);
}

#[test]
fn a_bracket_in_halves_thickens_as_the_whole_one_does() {
    // no edge of three faces: a crease that runs on through the joint of two flat halves
    let (h, z) = ([0.0, 15.0, 0.0], [0.0, 0.0, 20.0]);
    let halves = |slant: f64| {
        let mut all = vec![
            rect([-20.0, 0.0, 0.0], [40.0, 0.0, 0.0], h),
            rect([-20.0, -15.0, 0.0], [40.0, 0.0, 0.0], h),
        ];
        if slant > 0.0 {
            all.push(rect([20.0, 0.0, 0.0], h, z));
            all.push(rect([20.0, -15.0, 0.0], h, z));
        } else {
            all.push(rect([20.0, -15.0, 0.0], [0.0, 30.0, 0.0], z));
        }
        stitched(&all)
    };
    // a mitre outside, the corner once inside: 40 + 20 along the middle, and 1 more or less
    for (sheet, faces) in [(halves(1.0), 12), (halves(0.0), 10)] {
        for proofs in BOTH {
            for (how, right) in [
                (both(1.0), [3600.0, 3600.0]),
                (Thicken::Out(mm(2.0)), [3480.0, 3720.0]),
            ] {
                let done = made(&sheet, how, proofs).unwrap();
                let b = &done.body;
                let clean = with(proofs, |cx| check(b, cx, Scope::Full).unwrap());
                let got = vol(b);
                assert!(clean.is_clean(), "{clean:?}");
                assert!(right.iter().any(|r| (got - r).abs() < 1e-7), "{got}");
                assert_eq!(b.faces().len(), faces);
            }
        }
    }
}

#[test]
fn curved_ribs_and_floors_leave_no_sliver() {
    let x = [1.0, 0.0, 0.0];
    // a floor arched about an axis 40 below, half a pipe, its halves meeting at the top
    let arched = |up: f64| {
        let half = |a: f64| {
            let span = [a.to_radians(), (a + 90.0).to_radians()];
            arc([0.0, 0.0, -40.0], [0.0, -1.0, 0.0], x, 40.0, span, 30.0)
        };
        let flat = rect([0.0, -30.0, 0.0], [0.0, 30.0, 0.0], [0.0, 0.0, up]);
        stitched(&[half(0.0), half(90.0), flat])
    };
    let floor_of = 80.0 * PI * 30.0;
    // a rib that leaves the floor upright and bends over by a quarter turn of radius 5
    let bent = arc(
        [5.0, 30.0, 0.0],
        [0.0, -1.0, 0.0],
        x,
        5.0,
        [PI / 2.0, PI],
        30.0,
    );
    let mut all = floor();
    all.push(bent);
    let low = |r: f64| 0.5 * (r * r * asin(1.0 / r) + (r * r - 1.0).sqrt());
    let over = 5.0 * PI - (low(6.0) - low(4.0));
    right(&[
        (
            "rib on the arch",
            arched(20.0),
            floor_of + 30.0 * (120.0 - under(41.0)),
            11,
        ),
        (
            "rib in its hollow",
            arched(-20.0),
            floor_of + 30.0 * (under(39.0) - 40.0),
            11,
        ),
        ("bent rib", stitched(&all), 2400.0 + 30.0 * over, 11),
    ]);
}

#[test]
fn a_rib_near_the_floors_rim_stands_as_its_parts_do() {
    // nearer than the wall reaches the rib stands out over the floor's end
    let near = |past: f64| {
        let mut all = floor_past(past);
        all.push(rib(20.0, 0.0));
        stitched(&all)
    };
    let out = |past: f64| 2400.0 + 30.0 * (38.0 + (1.0 - past).max(0.0));
    right(&[
        ("3 from the rim", near(3.0), out(3.0), 11),
        ("1 from the rim", near(1.0), out(1.0), 9),
        ("0.5 from the rim", near(0.5), out(0.5), 11),
    ]);
}

#[test]
fn a_rib_inside_the_floor_is_said_and_one_that_stands_out_is_not() {
    for (high, volume, faces, says) in [
        (0.5, 2400.0, 8, true),
        (1.0, 2400.0, 8, true),
        (1.5, 2430.0, 11, false),
    ] {
        let sheet = tee(high, 0.0);
        let found = wrong(&format!("{high} high"), &sheet, volume, faces);
        assert!(found.is_empty(), "\n{}", found.join("\n"));
        let level =
            |s: &Surface| matches!(s, Surface::Plane(p) if p.frame().z().as_vec().z.abs() < 0.5);
        let rib = sheet.faces().find(|f| level(f.surface()));
        let rib = rib.unwrap().id();
        for proofs in BOTH {
            let done = made(&sheet, both(1.0), proofs).unwrap();
            assert_eq!(
                inside(&done),
                if says { vec![rib] } else { vec![] },
                "{high}"
            );
        }
    }
}

#[test]
fn what_is_not_joined_is_refused_naming_the_edge() {
    let y = [0.0, 30.0, 0.0];
    let at = |deg: f64| {
        let a = deg.to_radians();
        rect([0.0; 3], y, [20.0 * cos(a), 0.0, 20.0 * sin(a)])
    };
    let three = stitched(&[at(0.0), at(120.0), at(240.0)]);
    // two pairings into bends, of 60 + 120 and of 90 + 90 degrees
    let slants = stitched(&[at(0.0), at(60.0), at(150.0), at(270.0)]);
    let sided = tee(20.0, 0.0);
    // a wall through the edge that comes back to it round a square
    let z = [0.0, 0.0, 20.0];
    let back = stitched(&[
        rect([0.0; 3], y, z),
        rect([0.0, 0.0, -20.0], y, z),
        rect([0.0, 0.0, 20.0], y, [20.0, 0.0, 0.0]),
        rect([20.0, 0.0, 0.0], y, z),
        rect([0.0; 3], y, [20.0, 0.0, 0.0]),
    ]);
    let uneven = Thicken::Both {
        out: mm(1.0),
        inside: mm(0.5),
    };
    for (sheet, how, right) in [
        (&three, Thicken::Out(mm(2.0)), SharedWhy::SideNotSaid),
        (&three, uneven, SharedWhy::SideNotSaid),
        (&slants, both(1.0), SharedWhy::PairsAlike),
        (&back, both(1.0), SharedWhy::OnItself),
        (&sided, Thicken::Out(mm(2.0)), SharedWhy::SideNotSaid),
        (&sided, Thicken::In(mm(2.0)), SharedWhy::SideNotSaid),
        (&sided, uneven, SharedWhy::SideNotSaid),
    ] {
        let many: Vec<_> = sheet.edges().filter(|e| e.fins().len() > 2).collect();
        assert_eq!(many.len(), 1);
        for proofs in BOTH {
            match made(sheet, how, proofs).unwrap_err() {
                OffsetError::Unsupported(OffsetUnsupported::Sheet(SheetWhy::Shared {
                    edge,
                    why,
                })) => assert_eq!((edge, why), (many[0].id(), right)),
                other => panic!("{right:?}: {other:?}"),
            }
        }
    }
}

#[test]
fn a_film_thinner_than_the_resolution_goes() {
    // a rib a hair higher than the wall reaches, and one a hair nearer the floor's end
    let near = |past: f64| {
        let mut all = floor_past(past);
        all.push(rib(20.0, 0.0));
        stitched(&all)
    };
    for (by, stays) in [(5e-6, false), (2e-5, true)] {
        for (sheet, film, without, faces, says) in [
            (tee(1.0 + by, 0.0), 60.0 * by, 2400.0, 8, true),
            (near(1.0 - by), 30.0 * by, 3540.0, 9, false),
        ] {
            for proofs in BOTH {
                let done = made(&sheet, both(1.0), proofs).unwrap();
                let b = &done.body;
                let clean = with(proofs, |cx| check(b, cx, Scope::Full).unwrap());
                assert!(clean.is_clean(), "{by}: {clean:?}");
                if stays {
                    let off = vol(b) - without - film;
                    assert!(off.abs() < 1e-9, "{by}: {off}");
                    assert_eq!(b.faces().len(), 11, "{by}");
                } else {
                    // a wall moves by the film and no farther
                    let off = vol(b) - without;
                    assert!(off.abs() <= 600.0 * by + 1e-9, "{by}: {off}");
                    assert_eq!(b.faces().len(), faces, "{by}");
                }
                assert_eq!(inside(&done).len(), usize::from(says && !stays), "{by}");
            }
        }
    }
}

/// `sheet` thickened by 1 to each side on `grant` units, with what a caller's meter reads after it.
pub fn granted(
    sheet: &Brep,
    how: Thicken,
    grant: u64,
) -> (Result<Done<Thickened>, OffsetError>, u64) {
    let (doc, settings) = (Document::default(), Settings::new().with_budget(grant));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = thicken(sheet, how, Join::Extend, &mut cx);
    (made, scratch.charged())
}

/// Two ribs side by side on a floor: three parts, so a second one is taken out after a union.
fn two_ribs() -> Brep {
    let (y, z) = ([0.0, 30.0, 0.0], [0.0, 0.0, 20.0]);
    let floor = |x: f64, w: f64| rect([x, 0.0, 0.0], [w, 0.0, 0.0], y);
    stitched(&[
        floor(-20.0, 10.0),
        floor(-10.0, 20.0),
        floor(10.0, 10.0),
        rect([-10.0, 0.0, 0.0], y, z),
        rect([10.0, 0.0, 0.0], y, z),
    ])
}

#[test]
fn a_caller_is_told_the_work_and_a_grant_that_ends_ends_it() {
    let sheet = two_ribs();
    // three strips above and below, the ends and the long sides 4, each rib's sides and top 3
    right(&[("two ribs", two_ribs(), 2400.0 + 2.0 * 1140.0, 16)]);
    let (whole, told) = granted(&sheet, both(1.0), u64::MAX);
    assert!(whole.is_ok() && told > 100, "{told}");
    let mut ended = 0;
    for part in 0..=40 {
        let grant = told * part / 40;
        let (made, spent) = granted(&sheet, both(1.0), grant);
        match made {
            Ok(done) => assert_eq!(done.body.faces().len(), 16, "{grant}"),
            Err(e) if e.kind() == ErrorKind::Exhausted => ended += 1,
            Err(e) => panic!("{grant} of {told}: {e:?}"),
        }
        // no more is done than was granted, but for the step that was refused
        assert!(spent <= grant + told / 10, "{grant} of {told}: {spent}");
    }
    assert!(ended > 20, "{ended}");
}

/// A floor with its rib is clear, so a limit that is too small is what ends it: at every one below the
/// first that builds it is out of budget, never a sheet of which it is not clear what runs on.
#[test]
fn a_floor_and_its_rib_end_as_out_of_budget_until_they_build() {
    let sheet = tee(20.0, 0.0);
    let whole = granted(&sheet, both(1.0), u64::MAX);
    let told = whole.1;
    let same = |(made, spent): (Result<Done<Thickened>, OffsetError>, u64)| {
        let Done { body, report, .. } = made.unwrap();
        let faces = body.faces().len();
        (faces, vol(&body).to_bits(), report.work, spent)
    };
    let first = (0..4 * told).find_map(|grant| {
        let (made, spent) = granted(&sheet, both(1.0), grant);
        match made {
            Err(e) => {
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant}: {e:?}");
                None
            }
            made => Some((made, spent)),
        }
    });
    assert_eq!(same(first.unwrap()), same(whole));
}

#[test]
fn a_part_that_does_not_thicken_names_the_sheets_own_face() {
    // the rib bends by a quarter turn tighter than the wall
    let x = [1.0, 0.0, 0.0];
    let turn = [PI / 2.0, PI];
    let tight = arc([0.5, 30.0, 0.0], [0.0, -1.0, 0.0], x, 0.5, turn, 30.0);
    let mut all = floor();
    all.push(tight);
    let sheet = stitched(&all);
    let round = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
    let rib = sheet.faces().find(round).unwrap().id();
    for proofs in BOTH {
        let said = made(&sheet, both(1.0), proofs).unwrap_err();
        let named = format!("{said:?}");
        assert!(named.contains(&format!("{rib:?}")), "{rib:?}: {named}");
    }
}

/// Many sheets on one edge: whatever is granted, the search for those that run on ends with it.
#[test]
fn a_fan_of_many_sheets_ends_with_its_grant() {
    let y = [0.0, 30.0, 0.0];
    let fan: Vec<Brep> = (0..41)
        .map(|k| {
            let a = (4.0 * f64::from(k)).to_radians();
            rect([0.0; 3], y, [20.0 * cos(a), 0.0, 20.0 * sin(a)])
        })
        .collect();
    let sheet = stitched(&fan);
    // which side is asked for once every pair is read
    let one = Thicken::Out(mm(1.0));
    let (made, told) = granted(&sheet, one, u64::MAX);
    let refused = |e: &OffsetError, right: SharedWhy| {
        matches!(e, OffsetError::Unsupported(OffsetUnsupported::Sheet(
            SheetWhy::Shared { why, .. })) if *why == right)
    };
    assert!(refused(&made.unwrap_err(), SharedWhy::SideNotSaid));
    // a unit and a proof at the least for each of the 820 pairs
    assert!(told > 1640, "{told}");
    let grant = told / 2;
    let (made, spent) = granted(&sheet, one, grant);
    let e = made.unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Exhausted, "{e:?}");
    assert!(spent <= grant + 2, "{grant}: {spent}");
    // the stitch asks the same: a grant that ends there gives a body or says so, and no more
    let refs: Vec<&Brep> = fan.iter().collect();
    for part in 0..=10 {
        let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
        let settings = Settings::new().with_budget(told * part / 2);
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        match stitch(&refs, Want::Sheets, &mut cx) {
            Ok(s) => assert_eq!(s.done.body.faces().len(), 41),
            Err(e) => {
                let ended = matches!(e, scx_stitch::StitchError::Exhausted { .. });
                assert!(ended, "{part}: {e:?}");
            }
        }
    }
}

/// What a thicken reports is what it charged, and the first limit that is enough: there the body is the one
/// made without a limit, and with a unit less the thicken is out of budget. So it is for a sheet taken apart,
/// whose unions draw on the same budget, as for one that is not.
#[test]
fn the_work_charged_is_the_first_limit_that_is_enough() {
    let y = [0.0, 30.0, 0.0];
    let flat = || rect([0.0; 3], [20.0, 0.0, 0.0], y);
    let quarter = [0.0, PI / 2.0];
    let curved = arc(
        [0.0; 3],
        [0.0, -1.0, 0.0],
        [1.0, 0.0, 0.0],
        10.0,
        quarter,
        30.0,
    );
    let angle = stitched(&[flat(), rect([0.0; 3], y, [0.0, 0.0, 20.0])]);
    for (name, sheet) in [
        ("a floor with a rib", tee(20.0, 0.0)),
        ("two ribs", two_ribs()),
        ("webs", webs()),
        ("flat", flat()),
        ("curved", curved),
        ("an angle", angle),
    ] {
        let on = |limit: u64| {
            let (made, charged) = granted(&sheet, both(1.0), limit);
            let said = made.map(|Done { body, report, .. }| {
                assert_eq!(report.work, charged, "{name} on {limit}");
                (body.faces().len(), vol(&body).to_bits(), report.warnings)
            });
            (said, charged)
        };
        let whole = on(u64::MAX);
        assert!(whole.0.is_ok(), "{name}: {:?}", whole.0);
        let (_, told) = whole;
        assert_eq!(on(told), whole, "{name}: {told}");
        for short in 1..=20.min(told) {
            let (made, charged) = on(told - short);
            let ended = made.unwrap_err();
            assert_eq!(
                ended.kind(),
                ErrorKind::Exhausted,
                "{name}: {told} less {short}: {ended:?}"
            );
            // what was done until then is charged, a union that ran out too
            assert!(
                charged > told - short,
                "{name}: {told} less {short}: {charged}"
            );
        }
    }
}
