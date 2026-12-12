// Written for solidcorex. Apache-2.0.
//! A drum: a cylinder with a centre bore and eight radial holes at mid-height, cut by
//! successive subtraction (BO30, research 75), judged by its volume.
//!
//! With outer radius `R`, height `h`, bore `b` and holes of radius `a` (no two touching),
//! the drum is the annulus `pi (R^2 - b^2) h` less eight times a hole's share of it. A hole
//! along `x` meets the annulus over its disc `y^2 + z^2 <= a^2`, from `sqrt(b^2 - y^2)`
//! (through) or from its flat end at `s` (blind) out to `sqrt(R^2 - y^2)`. With
//! `y = a sin t` the share is `integral 2 a^2 cos^2 t (sqrt(R^2 - a^2 sin^2 t) - in) dt`
//! over a half turn: half the same integral over a whole turn of an analytic periodic
//! integrand, which the trapezoid rule gives to rounding.
//!
//! Each hole's seam is set at an angle about its axis and the holes at a phase from the
//! drum's seam. Before BO30 a section loop that crossed the drum's (or bore's) seam twice
//! and the hole's once, at three different points, was left open and refused as
//! `Defect(LooseSection)`: every seam angle but the one through the drum's seam point.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{PI, TAU};

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

/// A drum's sizes and how its holes sit.
#[derive(Clone, Copy, Debug)]
struct Drum {
    /// Outer radius.
    r: f64,
    /// Height.
    h: f64,
    /// Bore radius.
    bore: f64,
    /// Hole radius.
    hole: f64,
    /// A blind hole's depth from the outside; `None` for holes through into the bore.
    depth: Option<f64>,
    /// The first hole's angle from the drum's seam, in degrees.
    phase: f64,
    /// Each hole's seam, in degrees about its axis from the drum's axis.
    seam: f64,
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn cyl(f: &Frame, r: f64, h: f64) -> Brep {
    let doc = Document::default();
    cylinder(f, Length::from_mm(r), Length::from_mm(h), &doc)
        .unwrap()
        .body
}

/// `a - b` under the README's budget; the last cut's body checked against the contract
/// (whose cost grows with the body, about a second a cut in release by the eighth hole).
fn subtract(a: &Brep, b: &Brep, what: &str, last: bool) -> Brep {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let settings = Settings::new().with_budget(1_000_000_000);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, BooleanOp::Subtract, &mut cx)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .body;
    if last {
        scx_check::contract(&body, &mut cx, Contacts::Refused)
            .unwrap_or_else(|e| panic!("{what}: contract {e:?}"));
    }
    body
}

/// The drum, bore first, then the holes one at a time.
fn build(d: Drum) -> Brep {
    let up = [0.0, 0.0, 1.0];
    let outer = cyl(&frame([0.0; 3], up, [1.0, 0.0, 0.0]), d.r, d.h);
    let bore = cyl(
        &frame([0.0, 0.0, -1.0], up, [1.0, 0.0, 0.0]),
        d.bore,
        d.h + 2.0,
    );
    let mut body = subtract(&outer, &bore, &format!("{d:?} bore"), false);
    // A through hole starts inside the bore; every hole ends outside the drum.
    let start = d.depth.map_or(0.5 * d.bore, |k| d.r - k);
    let (ss, cs) = (sin(d.seam.to_radians()), cos(d.seam.to_radians()));
    for k in 0..8_u8 {
        let t = f64::from(k) * PI / 4.0 + d.phase.to_radians();
        let (s, c) = (sin(t), cos(t));
        let f = frame(
            [start * c, start * s, 0.5 * d.h],
            [c, s, 0.0],
            [-s * ss, c * ss, cs],
        );
        let hole = cyl(&f, d.hole, d.r + 5.0 - start);
        body = subtract(&body, &hole, &format!("{d:?} hole {k}"), k == 7);
    }
    body
}

/// The drum's volume by the integral in the module note (256 trapezoid nodes).
fn truth(d: Drum) -> f64 {
    let (r, b, a) = (d.r, d.bore, d.hole);
    let n = 256_u32;
    let share = (0..n)
        .map(|i| {
            let t = TAU * f64::from(i) / f64::from(n);
            let y = a * sin(t);
            let inner = d.depth.map_or_else(|| (b * b - y * y).sqrt(), |k| r - k);
            2.0 * a * a * cos(t) * cos(t) * ((r * r - y * y).sqrt() - inner)
        })
        .sum::<f64>()
        * PI
        / f64::from(n);
    PI * (r * r - b * b) * d.h - 8.0 * share
}

fn volume(b: &Brep) -> f64 {
    volume_to(b, 1e-10)
}

/// `b`'s volume to `rel` of itself.
fn volume_to(b: &Brep, rel: f64) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(rel).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn check(d: Drum) {
    let (got, want) = (volume(&build(d)), truth(d));
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{d:?}: volume {got} against {want}"
    );
}

const DRUM: Drum = Drum {
    r: 30.0,
    h: 20.0,
    bore: 8.0,
    hole: 3.0,
    depth: None,
    phase: 0.0,
    seam: 0.0,
};

/// A smaller drum, its holes off the drum's seam.
const OTHER: Drum = Drum {
    r: 26.0,
    h: 17.0,
    bore: 7.0,
    hole: 2.5,
    depth: None,
    phase: 10.0,
    seam: 0.0,
};

/// Seam 0 puts the hole's seam on the drum's at the section and always built; 90 and 137
/// were refused on the outer wall, `OTHER`'s phase on the bore as well.
#[test]
fn a_drum_with_radial_through_holes_is_its_closed_form() {
    for d in [
        Drum { seam: 90.0, ..DRUM },
        Drum {
            seam: 137.0,
            ..OTHER
        },
    ] {
        check(d);
    }
}

#[test]
fn a_drum_with_blind_radial_holes_is_its_closed_form() {
    check(Drum {
        depth: Some(12.0),
        seam: 90.0,
        ..DRUM
    });
}

/// `a op b` under the default settings, or its refusal.
fn outcome(a: &Brep, b: &Brep, which: BooleanOp) -> Result<Brep, BooleanError> {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, which, &mut cx).map(|d| d.body)
}

/// `DRUM` bored: the bore's seam at `+x`.
fn bored() -> Brep {
    let up = [0.0, 0.0, 1.0];
    let outer = cyl(&frame([0.0; 3], up, [1.0, 0.0, 0.0]), DRUM.r, DRUM.h);
    let bore = cyl(
        &frame([0.0, 0.0, -1.0], up, [1.0, 0.0, 0.0]),
        DRUM.bore,
        DRUM.h + 2.0,
    );
    subtract(&outer, &bore, "bore", false)
}

/// `body`, a union whose operands touch along a line within the resolution with material on
/// both sides: the crevice beside the line, thinner than the resolution between two solids, is
/// closed (PF2957; Brett's Q4-A and sub-resolution ruling (a)): one manifold solid the default
/// contract proves, every removal recorded `Closed`, and the volume `want` (the summed one)
/// plus at most their bound, read to 1e-10 of itself.
fn joined(body: &Brep, want: f64, what: &str) {
    assert_eq!(
        body.regions().filter(|r| r.is_solid()).count(),
        1,
        "{what}: one solid"
    );
    assert!(
        body.edges().all(|e| e.fins().len() == 2),
        "{what}: manifold"
    );
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::contract(body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{what}: contract {e:?}"));
    let removed = body.removed();
    assert!(!removed.is_empty(), "{what}: nothing recorded");
    assert!(
        removed
            .iter()
            .all(|r| r.how == scx_brep::op::Removal::Closed),
        "{what}: {removed:?}"
    );
    let bound: f64 = removed.iter().map(|r| r.bound).sum();
    let got = volume(body);
    assert!(
        got >= want - 1e-9 * want && got <= want + bound + 1e-9 * want,
        "{what}: volume {got} against {want}, bound {bound}"
    );
}

/// BO31, PF2887: a hole whose flat end lies on the bore's tangent plane touches the bore along
/// a ruling 6 long, with material on both sides of it. The wall between the hole and the
/// bore is thinner than the resolution beside the ruling, so it is opened (Brett's
/// sub-resolution ruling (a), (b)): wherever the ruling lies (phases 0, 22.5, 90 and 180 from
/// the bore's seam), with the end on the plane or `off` past it within the zone either way,
/// the result is a manifold solid whose mouth closes on the end's rim arcs (which lie within
/// the zone of the bore), one wall recorded as `Opened`, the volume (`DRUM` less one hole
/// from the end out) within its bound. Through holes start on the end, blind ones end on it;
/// seams 0 and 90 about the hole's axis. Before PF2887 an edge of four fins along the ruling
/// (`BO31b`, as the pin builds it): the mouth was not opened where its lines ran past the
/// end's rim.
#[test]
fn a_hole_whose_flat_end_touches_the_bore_along_a_line_opens_its_mouth_wherever_the_seam_lies() {
    let drum = bored();
    let (b, a) = (DRUM.bore, DRUM.hole);
    let want = truth(Drum {
        depth: Some(DRUM.r - b),
        ..DRUM
    });
    // `truth` takes eight holes; one is the annulus less an eighth of their share.
    let annulus = PI * (DRUM.r * DRUM.r - b * b) * DRUM.h;
    let want = annulus - (annulus - want) / 8.0;
    for phase in [0.0_f64, 22.5, 90.0, 180.0] {
        let (s, c) = (sin(phase.to_radians()), cos(phase.to_radians()));
        for off in [0.0, 5e-6, -5e-6] {
            // the hole's end `off` further out keeps a disc of the hole's by `off` more
            let want = want + PI * a * a * off;
            let e = b + off;
            for seam in [0.0_f64, 90.0] {
                let (ss, cs) = (sin(seam.to_radians()), cos(seam.to_radians()));
                let x = [-s * ss, c * ss, cs];
                let far = DRUM.r + 5.0;
                let through = cyl(&frame([e * c, e * s, 10.0], [c, s, 0.0], x), a, far - e);
                let blind = cyl(
                    &frame([far * c, far * s, 10.0], [-c, -s, 0.0], x),
                    a,
                    far - e,
                );
                for (what, hole) in [("through", through), ("blind", blind)] {
                    let what = format!("{what} phase {phase} off {off} seam {seam}");
                    let body = outcome(&drum, &hole, BooleanOp::Subtract)
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    let doc = Document::default();
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let settings = Settings::new();
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    scx_check::contract(&body, &mut cx, Contacts::Refused)
                        .unwrap_or_else(|e| panic!("{what}: contract {e:?}"));
                    let [r] = body.removed() else {
                        panic!("{what}: removed {:?}", body.removed());
                    };
                    assert_eq!(r.how, scx_brep::op::Removal::Opened, "{what}");
                    let got = volume_to(&body, 1e-13);
                    assert!(
                        (got - want).abs() <= r.bound,
                        "{what}: volume {got} against {want}, bound {}",
                        r.bound
                    );
                }
            }
        }
    }
}

/// BO31's sibling outside: a boss whose flat end lies on the drum's tangent plane, joined to
/// it, touches the drum along a ruling wherever the ruling lies: the crevice beside it is
/// closed, one solid ([`joined`], PF2957). Before PF2957 an edge of four fins along the
/// ruling under the radial contract (`BO31b`; the pin builds two solids sharing nothing,
/// docs/12 near-touch-union-two-lumps). Cut instead, only the drum is kept round the touch:
/// the annulus, manifold.
#[test]
fn a_boss_whose_flat_end_touches_the_drum_along_a_line_joins_it_wherever_the_seam_lies() {
    let drum = bored();
    let annulus = PI * (DRUM.r * DRUM.r - DRUM.bore * DRUM.bore) * DRUM.h;
    let boss_v = PI * DRUM.hole * DRUM.hole * 5.0;
    for phase in [0.0_f64, 22.5, 90.0, 180.0] {
        let (s, c) = (sin(phase.to_radians()), cos(phase.to_radians()));
        let boss = cyl(
            &frame([DRUM.r * c, DRUM.r * s, 10.0], [c, s, 0.0], [0.0, 0.0, 1.0]),
            DRUM.hole,
            5.0,
        );
        let what = format!("phase {phase}");
        let u = outcome(&drum, &boss, BooleanOp::Union).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        joined(&u, annulus + boss_v, &what);
        let cut = outcome(&drum, &boss, BooleanOp::Subtract).unwrap();
        assert!(cut.edges().all(|e| e.fins().len() <= 2), "{what}");
        let got = volume(&cut);
        assert!((got - annulus).abs() <= 1e-9 * annulus, "{what}: {got}");
    }
}

/// The same touch rim to rim: a block whose face lies on a cylinder's tangent plane along
/// the cylinder's seam, over its whole height, so the ruling ends on the rims of both. The
/// union closes the crevice beside it: one solid ([`joined`], PF2957). Before PF2957 an edge
/// of four fins (D5) under the radial contract, with the summed volume.
#[test]
fn a_block_touching_a_cylinder_along_its_whole_seam_joins_it() {
    let doc = Document::default();
    let c = cyl(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        8.0,
        20.0,
    );
    let b = block(
        &frame([8.0, -5.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [
            Length::from_mm(4.0),
            Length::from_mm(10.0),
            Length::from_mm(20.0),
        ],
        &doc,
    )
    .unwrap()
    .body;
    let want = PI * 64.0 * 20.0 + 4.0 * 10.0 * 20.0;
    for (x, y, order) in [(&c, &b, "c b"), (&b, &c, "b c")] {
        let u = outcome(x, y, BooleanOp::Union).unwrap_or_else(|e| panic!("{order}: {e:?}"));
        joined(&u, want, order);
    }
}

/// `BO31b`, the shape of corpus case `3665-join-extrude-column-on-floor-and-curved-walls#6`: a
/// 60 x 60 x 20 housing less an annular channel r 16..24, 10 deep, joined to a column r 4
/// standing 6 on the channel's floor on its mid circle, tangent to both walls. Each touch is a
/// ruling from the floor's rim to inside a wall, and of the column's side from its foot to
/// its top: material on both sides, so an edge of four fins wherever the walls' seams lie
/// (the column at 0, 22.5, 90 and 180 degrees from them). One solid, the radial contract,
/// and `72000 - 3104 pi` (the housing less `pi (24^2 - 16^2) 10`, plus `pi 4^2 6`).
#[test]
fn a_column_touching_both_channel_walls_is_four_fins_wherever_the_seams_lie() {
    let doc = Document::default();
    let up = [0.0, 0.0, 1.0];
    let ex = [1.0, 0.0, 0.0];
    let housing = block(
        &frame([-30.0, -30.0, 0.0], up, ex),
        [60.0, 60.0, 20.0].map(Length::from_mm),
        &doc,
    )
    .unwrap()
    .body;
    let outer = cyl(&frame([0.0, 0.0, 10.0], up, ex), 24.0, 11.0);
    let inner = cyl(&frame([0.0, 0.0, 10.0], up, ex), 16.0, 10.0);
    let channel = outcome(
        &outcome(&housing, &outer, BooleanOp::Subtract).unwrap(),
        &inner,
        BooleanOp::Union,
    )
    .unwrap();
    let want = 72000.0 - 3104.0 * PI;
    for phase in [0.0_f64, 22.5, 90.0, 180.0] {
        let (s, c) = (sin(phase.to_radians()), cos(phase.to_radians()));
        let column = cyl(
            &frame([20.0 * c, 20.0 * s, 10.0], up, [c, s, 0.0]),
            4.0,
            6.0,
        );
        let what = format!("phase {phase}");
        let body = outcome(&channel, &column, BooleanOp::Union)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert_eq!(
            body.edges().filter(|e| e.fins().len() == 4).count(),
            2,
            "{what}: edges of four fins"
        );
        assert_eq!(
            body.regions().filter(|r| r.is_solid()).count(),
            1,
            "{what}: solids"
        );
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let settings = Settings::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        scx_check::contract(&body, &mut cx, Contacts::Radial)
            .unwrap_or_else(|e| panic!("{what}: contract with radial edges {e:?}"));
        let got = volume(&body);
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{what}: volume {got} against {want}"
        );
    }
}
