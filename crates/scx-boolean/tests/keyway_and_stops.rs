// Written for solidcorex. Apache-2.0.
//! Two shapes whose features come to a contact and pass it (issue 704, from the case scripts of
//! pull request 723): a keyway cut through a bushing's wall, and two stops on one base that slide
//! past each other's corner. A volume alone does not tell the contact from its neighbours, so
//! the faces, the edges and the vertices are counted too.
//!
//! Volumes in closed form, worked out without a kernel. The keyway takes `x >= stop`, `|y| <= 3`
//! out of the ring between radii 8 and 12: the part of a disc of radius `r` beyond `x = stop`
//! within `|y| <= h` is `r^2 asin(h / r) + h (sqrt(r^2 - h^2) - 2 stop)`, `h` the lesser of 3 and
//! the half chord ([`beyond`]). The stops are boxes, less the column they share.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn block([x, y, z]: [f64; 3], size: [f64; 3]) -> Brep {
    let f = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    made::block(&f, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, kind: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, kind, &mut cx).unwrap().body
}

/// `b` is one solid, clean at Full, of volume `want` and with `counts` faces, edges, vertices.
fn is(b: &Brep, want: f64, counts: [usize; 3], what: &str) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = check(b, &mut cx, Scope::Full).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{what}: {found:?}"
    );
    let got = scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((got - want).abs() < 1e-5, "{what}: {got}, want {want}");
    assert_eq!(b.lumps().count(), 1, "{what}");
    let has = [b.faces().len(), b.edges().count(), b.vertices().count()];
    assert_eq!(has, counts, "{what}");
}

/// The area of the disc of radius `r` beyond `x = stop` within `|y| <= 3`.
fn beyond(r: f64, stop: f64) -> f64 {
    if stop >= r {
        return 0.0;
    }
    let h = (r * r - stop * stop).sqrt().min(3.0);
    r * r * fmath::asin(h / r) + h * ((r * r - h * h).sqrt() - 2.0 * stop)
}

/// A bushing, bore 8, outside 12, 20 long, its seams turned by `clock` degrees, and a keyway 6
/// wide cut in from the outside as far as `x = stop`.
fn bushing(stop: f64, clock: f64) -> Brep {
    let turn = clock.to_radians();
    let seam = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
    let rod = |r: f64, z: f64, h: f64| {
        let f = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, seam).unwrap();
        made::cylinder(
            &f,
            Length::from_mm(r),
            Length::from_mm(h),
            &Document::default(),
        )
        .unwrap()
        .body
    };
    let sleeve = op(
        &rod(12.0, 0.0, 20.0),
        &rod(8.0, -1.0, 22.0),
        BooleanOp::Subtract,
    );
    let key = block([stop, -3.0, -1.0], [8.0, 6.0, 22.0]);
    op(&sleeve, &key, BooleanOp::Subtract)
}

/// The keyway comes in from clear of the sleeve to an open bore. Where the seams stand changes
/// neither the volume nor a count.
#[test]
fn a_keyway_goes_through_a_bushing_s_wall_wherever_its_seams_are() {
    for (stop, counts) in [
        // it does not reach the sleeve
        (13.0, [4, 6, 4]),
        // only its floor cuts, its corners are outside: a flat
        (11.9999, [5, 9, 6]),
        // a blind keyway: two walls and a floor
        (10.0, [7, 15, 10]),
        // a web of 1e-4 is left at the middle of the floor
        (8.0001, [7, 15, 10]),
        // the floor has just opened the bore: a strip of it either side of the slit
        (7.9999, [8, 18, 12]),
        // past sqrt(55) nothing of the floor is left
        (6.0, [6, 12, 8]),
    ] {
        let want = 20.0 * (80.0 * PI - beyond(12.0, stop) + beyond(8.0, stop));
        for clock in [0.0, 90.0] {
            is(
                &bushing(stop, clock),
                want,
                counts,
                &format!("floor at {stop}, seams at {clock}"),
            );
        }
    }
}

/// The floor touches the outside along a line and cuts nothing; it touches the bore along one and
/// the web, which has no thickness there, is not kept. The slit ends where the web is still within
/// the resolution, 1e-5: at that limit it would be 0.0252982134 wide.
#[test]
fn a_keyway_that_touches_a_bushing_s_wall_along_a_line() {
    for clock in [0.0, 90.0] {
        is(
            &bushing(12.0, clock),
            1600.0 * PI,
            [4, 6, 4],
            &format!("the outside, seams at {clock}"),
        );
        let open = bushing(8.0, clock);
        is(
            &open,
            20.0 * (80.0 * PI - beyond(12.0, 8.0)),
            [8, 18, 12],
            &format!("the bore, seams at {clock}"),
        );
        let ends: Vec<Point3> = (open.vertices().map(scx_brep::Vertex::point))
            .filter(|p| p.y.abs() < 1.0 && (p.x - 8.0).abs() < 1e-3)
            .collect();
        assert_eq!(ends.len(), 4, "seams at {clock}: {ends:?}");
        for p in ends {
            // the web between the bore and the floor there, without cancellation
            let web = p.y * p.y / (8.0 + (64.0 - p.y * p.y).sqrt());
            assert!(web > 0.0 && web <= 1.000_001e-5, "seams at {clock}: {p:?}");
        }
    }
}

/// Two stops 10 by 8 and 8 high on a base 36 by 32 by 4, the second moved by `(dx, dy)` from
/// where its corner is on the first's.
fn stops([dx, dy]: [f64; 2]) -> Brep {
    let base = block([0.0; 3], [36.0, 32.0, 4.0]);
    let fixed = block([6.0, 6.0, 3.0], [10.0, 8.0, 9.0]);
    let sliding = block([16.0 + dx, 14.0 + dy, 3.0], [10.0, 8.0, 9.0]);
    let one = op(&base, &fixed, BooleanOp::Union);
    op(&one, &sliding, BooleanOp::Union)
}

/// The edges of more than two fins, each its fins and its ends.
fn shared(b: &Brep) -> Vec<(usize, [Point3; 2])> {
    b.edges()
        .filter(|e| e.fins().count() != 2)
        .map(|e| {
            let ends = e.ends().map(|v| b.vertex(v).unwrap().point());
            (e.fins().count(), ends)
        })
        .collect()
}

/// Apart, past the corner on one side, with a shared strip of wall and overlapping. Three of the
/// four have one volume.
#[test]
fn two_stops_slide_past_each_other_s_corner() {
    for (by, volume, counts) in [
        ([2.0, 2.0], 5888.0, [16, 36, 24]),
        ([-2.0, 2.0], 5888.0, [16, 36, 24]),
        // the walls x = 16 meet over 2 mm: the tops and nothing else become one face
        ([0.0, -2.0], 5888.0, [15, 36, 24]),
        ([-2.0, -1.0], 5872.0, [15, 36, 24]),
    ] {
        let b = stops(by);
        is(&b, volume, counts, &format!("{by:?}"));
        assert!(shared(&b).is_empty(), "{by:?}: {:?}", shared(&b));
    }
}

/// Corner on corner the stops meet along one upright line: an edge of four walls, from the base's
/// top to the stops'. The volume is that of stops apart.
#[test]
fn two_stops_corner_on_corner_share_one_edge_of_four_walls() {
    let b = stops([0.0, 0.0]);
    is(&b, 5888.0, [16, 35, 22], "corner on corner");
    let [(4, ends)] = shared(&b)[..] else {
        panic!("{:?}", shared(&b));
    };
    let mut heights = ends.map(|p| {
        assert_eq!([p.x, p.y], [16.0, 14.0], "{p:?}");
        p.z
    });
    heights.sort_by(f64::total_cmp);
    assert_eq!(heights, [4.0, 12.0]);
}
