// Written for solidcorex. Apache-2.0.
//! `sweep` by rails or along a helix (PF1044, module `sweep::skin`): the walls the loft
//! through the profile placed at the stations, as the pin's `sweep_controlled` skins them,
//! judged against closed forms.
//!
//! - one straight rail diverging from the path scales a square as `(d_0 + s x) / d_0`, so
//!   the volume is the frustum's `A L (1 + k + k^2) / 3` (the pin's
//!   `a_diverging_rail_scales_as_its_distance`, `controlled_sweep.rs`), its faces a cap at
//!   each end and a wall per profile line;
//! - a rail that only stretches the profile across makes a circle an ellipse of semi-axes
//!   `1` and `s(x)`, the area linear, the volume `pi L (1 + k) / 2`; each circle is cut in
//!   halves, so its wall is two faces;
//! - a disc, and a square with a round hole, along a helix: their centroid stays on the path
//!   and the section is square to it, so the volume is the area times the helix's length
//!   (Pappus); the skin is the pin's (sampled between the stations), so the volume is held
//!   to `1e-9` relative (the pin's own skin of the disc is `2.5e-10` off);
//! - a profile reaching the helix's centre of curvature is refused `TightArc`, and a helix
//!   in a path with a corner is still `HelixPiece`.
//!
//! The pin's other `controlled_sweep.rs` tests (scaled and twisted squares, the faces'
//! roles, axial twists, corner and closed refusals, SolidCraft's limits) are shape laws
//! along lines, built by the procedural walls (`sweep_along.rs`, `sweep_laws.rs`).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{PI, TAU};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_make::{
    LawFault, MakeError, Path, PathFrame, Piece, Rail, RailFit, Rails, Refusal, Shape, Stop as At,
    Unsupported, Wall, sweep, sweep_open,
};
use scx_mass::{Mass, MassSpec, RelAccuracy, area, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Polycurve, Region, Segment};
use scx_testkit::bodies::check::{Tolerance, violations};

const L: f64 = 10.0;

fn doc() -> Document {
    Document::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn path(pieces: &[Piece]) -> Path {
    Path::new(pieces, doc().resolution()).unwrap()
}

fn square(h: f64) -> Vec<Segment> {
    let q = |x: f64, y: f64| Point2::new(x, y);
    let c = [q(-h, -h), q(h, -h), q(h, h), q(-h, h)];
    (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect()
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, doc().resolution()).unwrap()
}

fn up(len: f64) -> Path {
    path(&[Piece::Line {
        from: p(0.0, 0.0, 0.0),
        to: p(0.0, 0.0, len),
    }])
}

fn base() -> Frame {
    Frame::new(p(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap()
}

fn railed(from: Point3, to: Point3, fit: RailFit) -> PathFrame {
    PathFrame::Railed {
        rails: Rails::One(Rail::Line { from, to }),
        fit,
    }
}

/// A helix of radius `a` about z through the origin, rising `b` per radian, `angle` long,
/// from `(a, 0, 0)`, and the frame square to it there.
fn helix(a: f64, b: f64, angle: f64) -> (Path, Frame) {
    let h = path(&[Piece::Helix {
        centre: p(0.0, 0.0, 0.0),
        axis: UnitVec3::Z,
        start: p(a, 0.0, 0.0),
        angle,
        rise: b,
    }]);
    let plane = Frame::new(p(a, 0.0, 0.0), Vec3::new(0.0, a, b), Vec3::X).unwrap();
    (h, plane)
}

/// Every edge between two faces, the BR8 oracle silent and the kernel's contract kept. (A
/// hole's walls are the cut tool's faces, used against their surfaces' sense, so neither the
/// fins' senses nor the surfaces' fronts are compared here: the contract judges them.)
fn assert_closed(b: &Brep) {
    for e in b.edges() {
        assert_eq!(e.fins().count(), 2, "{:?}", e.id());
    }
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
    let (settings, mut scratch, stop, d) = (Settings::new(), Scratch::new(), Stop::new(), doc());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn measure(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn assert_rel(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: {got} vs {want} ({:e} relative)",
        (got - want).abs() / want.abs()
    );
}

const SKIN: Option<Basis> = Some(Basis::Sampled {
    owed: Owed::PathSkin,
});

/// The pin's `a_diverging_rail_scales_as_its_distance`: a square of side 2 along 10 up z,
/// one straight rail from `(4, 0, 0)` at slope `0.1`: the frustum of end scale `5 / 4`. The
/// sections vary linearly along a straight path, which the skin reproduces.
#[test]
fn a_diverging_rail_scales_as_its_distance() {
    let (d0, slope) = (4.0, 0.1);
    let frame = railed(p(d0, 0.0, 0.0), p(d0 + slope * L, 0.0, L), RailFit::Scale);
    let r = region(square(1.0), Vec::new());
    let made = sweep(&r, &base(), &up(L), &frame, &mut PlainCx::new().cx(&doc())).unwrap();
    assert_closed(&made.body);
    let k = (d0 + slope * L) / d0;
    let want = 4.0 * L * (1.0 + k + k * k) / 3.0;
    assert_rel(measure(&made.body).volume, want, 1e-9, "frustum");
    // a cap at each end and a wall per profile line, the skin owing its bound between
    // the stations
    let f = &made.faces;
    assert_eq!(f.basis, SKIN);
    assert!(f.start.len() == 1 && f.end.len() == 1);
    assert_eq!(f.walls.len(), 1);
    assert_eq!(f.walls[0].len(), 1);
    assert_eq!(f.walls[0][0].len(), 4);
    assert!(f.walls[0][0].iter().all(|w| matches!(w, Wall::Face(_))));
    assert_eq!(made.body.faces().count(), 6);
}

/// A unit circle stretched only across by a rail at slope `0.1` from `(4, 0, 0)`: an
/// ellipse of semi-axes `1` (along y) and `s(x) = 1 + 0.1 z / 4` (along the rail), its area
/// `pi s` linear in z, the volume `pi L (1 + k) / 2`. The circle's wall is one
/// closed face, as the pin's (PF7366).
#[test]
fn a_stretching_rail_makes_a_circle_an_ellipse() {
    let frame = railed(p(4.0, 0.0, 0.0), p(5.0, 0.0, L), RailFit::Stretch);
    let disc = region(
        vec![Segment::circle(Point2::new(0.0, 0.0), 1.0, Sense::Forward)],
        Vec::new(),
    );
    let made = sweep(
        &disc,
        &base(),
        &up(L),
        &frame,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_closed(&made.body);
    let k = 1.25;
    assert_rel(
        measure(&made.body).volume,
        PI * L * (1.0 + k) / 2.0,
        1e-9,
        "elliptic frustum",
    );
    assert_eq!(made.faces.basis, SKIN);
    assert!(matches!(made.faces.walls[0][0][0], Wall::Face(_)));
    // the wall's seam and an edge round each end
    assert_eq!(
        (made.body.faces().count(), made.body.edges().count()),
        (3, 3)
    );
}

/// The frame at the origin whose plane leans by `deg` from square to z, about x.
fn leaning(deg: f64) -> Frame {
    let (s, c) = fmath::sin_cos(deg.to_radians());
    Frame::new(p(0.0, 0.0, 0.0), Vec3::new(0.0, -s, c), Vec3::X).unwrap()
}

/// [`leaning`] about y, so that the leaning direction is the one a rail along x sizes.
fn leaning_across(deg: f64) -> Frame {
    let (s, c) = fmath::sin_cos(deg.to_radians());
    Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(-s, 0.0, c),
        Vec3::new(c, 0.0, s),
    )
    .unwrap()
}

/// A profile leaning by `a` along a line, sized from 1 to 2 by a straight rail (PF7963; refused
/// `Placement` before). A point `w` of it goes to `s t + (w . t) t + m(s) w'`, `w'` its part square
/// to the line, sized both ways or only across: the volume element is the size's (`k^2` or `k`)
/// times `cos a`, and a term linear in `w` that is nothing over a profile centred on the path. So
/// the volume is `A cos a L (1 + k + k^2) / 3`, or `A cos a L (1 + k) / 2`. The sections go
/// linearly along the line, which the skin reproduces. The pin builds the same leaning about x; it
/// was not run leaning about y, where the rail sizes the leaning direction itself.
#[test]
fn a_leaning_profile_is_sized_by_a_rail_along_a_line() {
    let circle = |r: f64| vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)];
    let shapes = [
        ("disc", region(circle(1.0), Vec::new()), PI, 3),
        ("square", region(square(1.0), Vec::new()), 4.0, 6),
        (
            "square with a hole",
            region(square(1.0), vec![circle(0.5)]),
            4.0 - 0.25 * PI,
            7,
        ),
    ];
    let k = 2.0;
    let fits = [
        (RailFit::Scale, (1.0 + k + k * k) / 3.0),
        (RailFit::Stretch, (1.0 + k) / 2.0),
    ];
    for deg in [5.0_f64, 30.0, 60.0] {
        for (name, profile, area, faces) in &shapes {
            for (fit, grown) in fits {
                for (about, plane) in [("x", leaning(deg)), ("y", leaning_across(deg))] {
                    let what = format!("{name} at {deg} degrees about {about}, {fit:?}");
                    let frame = railed(p(3.0, 0.0, 0.0), p(6.0, 0.0, L), fit);
                    let cx = &mut PlainCx::new();
                    let made = sweep(profile, &plane, &up(L), &frame, &mut cx.cx(&doc()))
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    assert_closed(&made.body);
                    let want = area * fmath::cos(deg.to_radians()) * L * grown;
                    assert_rel(measure(&made.body).volume, want, 1e-9, &what);
                    assert_eq!(made.faces.basis, SKIN, "{what}");
                    assert_eq!(made.body.faces().count(), *faces, "{what}");
                }
            }
        }
    }
}

/// A disc leaning 30 degrees round a quarter of an arc of radius 10, a rail beside it at one
/// distance: it is turned rigidly about the arc's axis, so the volume is its area times the
/// centroid's way along its normal, `pi cos 30 R angle` (Pappus), to the skin's bound between
/// the stations.
#[test]
fn a_leaning_disc_along_an_arc_keeps_its_size_beside_a_rail() {
    let (r, angle) = (10.0, 0.5 * PI);
    let arc = path(&[Piece::Arc {
        centre: p(r, 0.0, 0.0),
        axis: UnitVec3::Y,
        start: p(0.0, 0.0, 0.0),
        angle,
    }]);
    let frame = PathFrame::Railed {
        rails: Rails::One(Rail::Arc {
            centre: p(r, 0.0, 0.0),
            axis: UnitVec3::Y,
            start: p(-3.0, 0.0, 0.0),
            angle,
        }),
        fit: RailFit::Scale,
    };
    let disc = region(
        vec![Segment::circle(Point2::new(0.0, 0.0), 1.0, Sense::Forward)],
        Vec::new(),
    );
    let made = sweep(
        &disc,
        &leaning(30.0),
        &arc,
        &frame,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_closed(&made.body);
    let want = PI * fmath::cos(PI / 6.0) * r * angle;
    assert_rel(measure(&made.body).volume, want, 1e-7, "leaning elbow");
    assert_eq!(made.body.faces().count(), 3);
}

/// A disc leaning 30 degrees along a helix, a rail up the helix's own axis: the rail stays at one
/// distance and its line to the path turns with it, so the disc is carried by the screw. Every
/// point goes at a velocity linear in its place, so the volume is the disc's area times its
/// centre's way across its plane, `pi r^2 cos 30` times the helix's length.
#[test]
fn a_leaning_disc_along_a_helix_is_carried_by_the_screw() {
    let (a, b, angle) = (10.0, 5.0 / TAU, 1.5 * TAU);
    let (h, square) = helix(a, b, angle);
    let (s, c) = fmath::sin_cos(PI / 6.0);
    let (t, x) = (square.z().as_vec(), Vec3::X);
    let plane = Frame::new(p(a, 0.0, 0.0), t * c + t.cross(x) * s, x).unwrap();
    let frame = railed(
        p(0.0, 0.0, -5.0),
        p(0.0, 0.0, b * angle + 5.0),
        RailFit::Scale,
    );
    let disc = region(
        vec![Segment::circle(Point2::new(0.0, 0.0), 1.0, Sense::Forward)],
        Vec::new(),
    );
    let made = sweep(&disc, &plane, &h, &frame, &mut PlainCx::new().cx(&doc())).unwrap();
    assert_closed(&made.body);
    let want = PI * c * angle * fmath::hypot(a, b);
    assert_rel(
        measure(&made.body).volume,
        want,
        1e-7,
        "leaning helical tube",
    );
    assert_eq!(made.body.faces().count(), 3);
}

/// The chain `at` leaning 30 degrees, swept up z by a rail from `(1, 0, 0)` that sizes it both ways
/// from 1 to `k`.
fn chain_sized(at: &[Point2], k: f64) -> Result<Brep, MakeError> {
    let lines = at.windows(2).map(|w| Segment::line(w[0], w[1])).collect();
    let chain = Polycurve::new(lines, doc().resolution()).unwrap();
    let frame = railed(p(1.0, 0.0, 0.0), p(k, 0.0, L), RailFit::Scale);
    let cx = &mut PlainCx::new();
    sweep_open(&chain, &leaning(30.0), &up(L), &frame, &mut cx.cx(&doc())).map(|m| m.body)
}

/// A sheet of a wall for each line of `at`, no finding on it, of the law's own area: the point `f`
/// along a line at a height `z` of the path goes to `(m x, m y cos 30, z + y / 2)`, `m = 1 + (k - 1)
/// z / L`, and the area is the integral of the cross of its two partials (Simpson's rule).
fn assert_walls_of(b: &Brep, at: &[Point2], k: f64) {
    let (s, c) = fmath::sin_cos(PI / 6.0);
    let g = (k - 1.0) / L;
    let n = 200;
    let rule = |i: i32| match i {
        0 => 1.0,
        i if i == n => 1.0,
        i if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    let mut want = 0.0;
    for w in at.windows(2) {
        let d = w[1] - w[0];
        for i in 0..=n {
            for j in 0..=n {
                let (f, z) = (f64::from(i) / f64::from(n), L * f64::from(j) / f64::from(n));
                let (q, m) = (w[0] + d * f, 1.0 + g * z);
                let along = Vec3::new(m * d.x, m * c * d.y, s * d.y);
                let up = Vec3::new(g * q.x, g * c * q.y, 1.0);
                want += rule(i) * rule(j) * along.cross(up).length();
            }
        }
    }
    want *= L / (9.0 * f64::from(n) * f64::from(n));
    let got = area(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_rel(got.value, want, 1e-8, "walls");
    assert_eq!(b.faces().count(), at.len() - 1);
    let report =
        scx_check::check(b, &mut PlainCx::new().cx(&doc()), scx_check::Scope::Full).unwrap();
    assert!(
        report.list.is_empty() && report.undecided.is_empty(),
        "{:?} {:?}",
        report.list,
        report.undecided
    );
}

/// An open chain beside the path is a sheet while its sections stack, and refused where they pass
/// one another (review 1248L): sized by `1 + 4 s`, its first line at `s = 3/4` and its last at
/// `s = 1/4` both hold `(X, 4 cos 30, 1.25)`, two walls that are no neighbours crossing.
#[test]
fn a_leaning_chain_beside_the_path_is_refused_where_its_walls_may_cross() {
    let at = [(-1.0, 1.0), (1.0, 1.0), (1.0, 2.0), (-1.0, 2.0)].map(|(x, y)| Point2::new(x, y));
    assert_walls_of(&chain_sized(&at, 2.0).unwrap(), &at, 2.0);
    let e = chain_sized(&at, 41.0).unwrap_err();
    assert!(
        matches!(
            e,
            MakeError::Refused(Refusal::Law(LawFault::SizedPast { stop: At::At(0.0) }))
        ),
        "{e:?}"
    );
}

/// A solid beside the path is refused so too, its one round wall crossing itself. Leaning 30
/// degrees, sized by `1 + 4 s`, the point `(x, y)` goes to `((1 + 4 s) x, (1 + 4 s) y cos 30, s + y /
/// 2)`: the disc's nearest point `(0, 1)` at `s = 3/4` and its farthest `(0, 2)` at `s = 1/4` are one
/// place. Round the path the disc builds at that rate.
#[test]
fn a_leaning_disc_beside_the_path_is_refused_where_its_wall_may_cross_itself() {
    let sized = |centre: Point2, k: f64| {
        let disc = region(
            vec![Segment::circle(centre, 0.5, Sense::Forward)],
            Vec::new(),
        );
        let frame = railed(p(1.0, 0.0, 0.0), p(k, 0.0, L), RailFit::Scale);
        let cx = &mut PlainCx::new();
        sweep(&disc, &leaning(30.0), &up(L), &frame, &mut cx.cx(&doc()))
    };
    let (beside, round) = (Point2::new(0.0, 1.5), Point2::new(0.0, 0.0));
    assert_closed(&sized(beside, 2.0).unwrap().body);
    let e = sized(beside, 41.0).unwrap_err();
    assert!(
        matches!(
            e,
            MakeError::Refused(Refusal::Law(LawFault::SizedPast { .. }))
        ),
        "{e:?}"
    );
    let made = sized(round, 41.0).unwrap();
    assert_closed(&made.body);
    let want = 0.25 * PI * fmath::cos(PI / 6.0) * L * (1.0 + 41.0 + 41.0 * 41.0) / 3.0;
    assert_rel(
        measure(&made.body).volume,
        want,
        1e-9,
        "disc round the path",
    );
}

/// A small hole ahead of the path in a disc round it: the disc's wall runs back through its own section
/// at the start, the hole's never does, so the hole's sections stack, though it neither goes round the
/// path nor is nested (review 1264N). Leaning 30 degrees and sized by `m = 1 + 3 s`, the point `(x, y)`
/// goes to `(m x, m y cos 30, s + y / 2)`, a volume element of `cos 30 m (m - 3 y / 2)`: with the area `A`
/// and the mean height `y` of the hole its volume is `A cos 30 (3310 - 160 * 3 y / 2)`, and the disc's
/// `pi cos 30 3310`. The hole is a circle, and a cubic over its chord
/// `2 a` with its controls `a` apart and `h` deep, `1.05 a h` in area and `15 h / 49` deep on average.
#[test]
fn a_hole_that_goes_on_is_kept_where_the_outer_wall_runs_back() {
    let q = Point2::new;
    let (a, h, top) = (0.1, 0.2, -0.3);
    let (from, to) = (q(-a, top), q(a, top));
    let bowl = vec![
        Segment::cubic(from, q(-0.5 * a, top - h), q(0.5 * a, top - h), to),
        Segment::line(to, from),
    ];
    let round = vec![Segment::circle(q(0.0, -0.4), 0.1, Sense::Forward)];
    for (what, hole, area, y) in [
        ("circle", round, 0.01 * PI, -0.4),
        ("bowl", bowl, 1.05 * a * h, top - 15.0 * h / 49.0),
    ] {
        // a hole goes clockwise
        let hole = hole.iter().rev().map(Segment::reversed).collect();
        let disc = vec![Segment::circle(q(0.0, 0.0), 1.0, Sense::Forward)];
        let frame = railed(p(1.0, 0.0, 0.0), p(31.0, 0.0, L), RailFit::Scale);
        let cx = &mut PlainCx::new();
        let r = region(disc, vec![hole]);
        let made = sweep(&r, &leaning(30.0), &up(L), &frame, &mut cx.cx(&doc())).unwrap();
        assert_closed(&made.body);
        let want = fmath::cos(PI / 6.0) * (PI * 3310.0 - area * (3310.0 - 240.0 * y));
        assert_rel(measure(&made.body).volume, want, 1e-8, what);
    }
}

/// An open chain that goes round the path is a sheet however fast it is sized.
#[test]
fn a_leaning_chain_round_the_path_is_sized_as_fast_as_asked() {
    let at = [(1.0, -1.0), (1.0, 1.0), (-1.0, 1.0), (-1.0, -1.0)].map(|(x, y)| Point2::new(x, y));
    for k in [2.0, 41.0] {
        assert_walls_of(&chain_sized(&at, k).unwrap(), &at, k);
    }
}

/// An open chain that takes the whole turn is refused at such a rate, its two ends on one ray
/// (review 1251Q). Sized by `1 + 4 s`, the end `(0, y)` goes to `(0, (1 + 4 s) y cos 30, s + y / 2)`:
/// `(0, 1.75)` at `s = 5/4` and `(0, 3)` at `s = 5/8` are one place, `(0, 10.5 cos 30, 2.125)`, where
/// the first wall's edge and the last's cross at two slopes. A last end a hair short of that ray is no
/// better shown, and one past it is over a turn. Stopped well short, the chain is the law's sheet, and
/// slowly sized, its sections stacked, it may take the turn.
#[test]
fn a_leaning_chain_whose_ends_meet_on_one_ray_is_refused() {
    let ending = |x: f64| {
        [(0.0, 1.75), (-2.0, 0.0), (0.0, -2.0), (2.0, 0.0), (x, 3.0)]
            .map(|(x, y)| Point2::new(x, y))
    };
    for x in [0.0, 1e-9, -0.5] {
        let e = chain_sized(&ending(x), 41.0).unwrap_err();
        assert!(
            matches!(
                e,
                MakeError::Refused(Refusal::Law(LawFault::SizedPast { stop: At::At(0.0) }))
            ),
            "{x}: {e:?}"
        );
    }
    assert_walls_of(
        &chain_sized(&ending(0.5), 41.0).unwrap(),
        &ending(0.5),
        41.0,
    );
    assert_walls_of(&chain_sized(&ending(0.0), 2.0).unwrap(), &ending(0.0), 2.0);
}

/// A leaning profile sized so fast that its sections pass one another is still a body with a
/// simple boundary. A square of side 1 leaning 60 degrees, sized by `1 + g s`: its leading edge is
/// `h = sin 60 / 2` ahead along the line, and past `g = 1 / h = 2.31` the wall from that edge starts
/// behind the start cap's plane. It flares outside the cap, a reflex edge, and crosses nothing: every
/// wall point lies on the square's outline grown, so off the smaller cap and off every other wall.
/// Both sides of that rate are the closed form, as the pin builds them.
#[test]
fn a_leaning_profile_sized_past_its_own_way_is_a_simple_body() {
    let r = region(square(0.5), Vec::new());
    for g in [2.0, 2.9] {
        let k = 1.0 + g * L;
        let frame = railed(p(1.0, 0.0, 0.0), p(k, 0.0, L), RailFit::Scale);
        let cx = &mut PlainCx::new();
        let made = sweep(&r, &leaning(60.0), &up(L), &frame, &mut cx.cx(&doc())).unwrap();
        assert_closed(&made.body);
        let want = 0.5 * L * (1.0 + k + k * k) / 3.0;
        assert_rel(measure(&made.body).volume, want, 1e-9, "sized fast");
        let report = scx_check::check(
            &made.body,
            &mut PlainCx::new().cx(&doc()),
            scx_check::Scope::Full,
        )
        .unwrap();
        assert!(
            report.list.is_empty() && report.undecided.is_empty(),
            "{g}: {:?} {:?}",
            report.list,
            report.undecided
        );
    }
}

/// A plane that holds the line sweeps nothing by a rail either, and a profile off the path's
/// start is refused, leaning or not.
#[test]
fn a_profile_along_the_line_or_off_its_start_is_refused_by_a_rail() {
    let frame = railed(p(3.0, 0.0, 0.0), p(6.0, 0.0, L), RailFit::Scale);
    let r = region(square(1.0), Vec::new());
    let off = |f: Frame| Frame::new(p(0.0, 0.5, 0.0), f.z().as_vec(), Vec3::X).unwrap();
    let held = Frame::new(p(0.0, 0.0, 0.0), Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    for plane in [held, off(base()), off(leaning(30.0))] {
        let e = sweep(&r, &plane, &up(L), &frame, &mut PlainCx::new().cx(&doc())).unwrap_err();
        assert!(
            matches!(e, MakeError::Refused(Refusal::Placement { .. })),
            "{plane:?}: {e:?}"
        );
    }
}

/// A disc of radius 1 along one and a half turns of a helix of radius 10 rising `5 / 2 pi`
/// per radian: the volume is `pi` times the helix's length `angle sqrt(a^2 + b^2)`.
#[test]
fn a_disc_along_a_helix_has_pappus_s_volume() {
    let (a, b, angle) = (10.0, 5.0 / TAU, 1.5 * TAU);
    let (h, plane) = helix(a, b, angle);
    let disc = region(
        vec![Segment::circle(Point2::new(0.0, 0.0), 1.0, Sense::Forward)],
        Vec::new(),
    );
    let made = sweep(
        &disc,
        &plane,
        &h,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_closed(&made.body);
    let length = angle * fmath::hypot(a, b);
    assert_rel(
        measure(&made.body).volume,
        PI * length,
        1e-9,
        "helical tube",
    );
    assert_eq!(made.faces.basis, SKIN);
}

/// A square of half-width 2 with a round hole of radius 1, twisted a quarter turn along
/// half a turn of the helix: the hole's tube is cut from the square's, the volume
/// `(16 - pi)` times the helix's length; every wall traced through the cut.
#[test]
fn a_square_with_a_hole_along_a_helix_keeps_its_hole() {
    let (a, b, angle) = (10.0, 1.0, PI);
    let (h, plane) = helix(a, b, angle);
    let hole = vec![Segment::circle(Point2::new(0.0, 0.0), 1.0, Sense::Reversed)];
    let r = region(square(2.0), vec![hole]);
    let twisted = PathFrame::Shaped(Shape {
        twist: PI / 2.0,
        ..Shape::PLAIN
    });
    let made = sweep(&r, &plane, &h, &twisted, &mut PlainCx::new().cx(&doc())).unwrap();
    assert_closed(&made.body);
    let length = angle * fmath::hypot(a, b);
    assert_rel(
        measure(&made.body).volume,
        (16.0 - PI) * length,
        1e-9,
        "holed helical sweep",
    );
    let f = &made.faces;
    assert_eq!(f.walls[0].len(), 2);
    let ids: Vec<_> = made.body.faces().map(scx_brep::Face::id).collect();
    for w in f.walls[0].iter().flatten() {
        let Wall::Face(id) = *w else { panic!("{w:?}") };
        assert!(ids.contains(&id), "{id:?}");
    }
    assert!(f.start.len() == 1 && f.end.len() == 1);
    assert!(f.start.iter().chain(&f.end).all(|g| ids.contains(g)));
}

/// A square reaching past a tight helix's centre of curvature (radius 2 rising 1 per
/// radian: `(4 + 1) / 2 = 2.5`) is refused by name; a helix after a corner is not skinned.
#[test]
fn a_tight_helix_and_a_cornered_one_are_refused() {
    let (h, plane) = helix(2.0, 1.0, PI);
    let r = region(square(2.0), Vec::new());
    let e = sweep(
        &r,
        &plane,
        &h,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err();
    assert!(
        matches!(
            e,
            MakeError::Refused(Refusal::TightArc { piece: 0, radius, .. })
                if (radius - 2.5).abs() < 1e-12
        ),
        "{e:?}"
    );
    // a line down to the helix's start meeting it at a corner
    let cornered = path(&[
        Piece::Line {
            from: p(2.0, 0.0, -5.0),
            to: p(2.0, 0.0, 0.0),
        },
        Piece::Helix {
            centre: p(0.0, 0.0, 0.0),
            axis: UnitVec3::Z,
            start: p(2.0, 0.0, 0.0),
            angle: PI,
            rise: 1.0,
        },
    ]);
    let plane = Frame::new(p(2.0, 0.0, -5.0), Vec3::Z, Vec3::X).unwrap();
    let small = region(square(0.5), Vec::new());
    let e = sweep(
        &small,
        &plane,
        &cornered,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_err();
    assert_eq!(
        e,
        MakeError::Unsupported(Unsupported::HelixPiece { piece: 1 })
    );
}

/// The area enclosed by `point` over `s` in `[0, 1]` (closed by the profile's other
/// segments): Green's `int x dy`, Gauss-Legendre over 400 panels of 5 points (exact for a
/// polynomial up to degree 9; a rational's error far below the test's `1e-9`). Independent of
/// the kernel: the curve's own formula, evaluated here.
fn green(point: impl Fn(f64) -> (f64, f64, f64, f64)) -> f64 {
    let nodes = [
        (0.0, 128.0 / 225.0),
        (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (-0.906_179_845_938_664, 0.236_926_885_056_189_1),
        (0.906_179_845_938_664, 0.236_926_885_056_189_1),
    ];
    let n = 400;
    let h = 1.0 / f64::from(n);
    let mut sum = 0.0;
    for k in 0..n {
        let mid = (f64::from(k) + 0.5) * h;
        for (x, w) in nodes {
            let (px, _, _, dy) = point(mid + 0.5 * h * x);
            sum += w * 0.5 * h * px * dy;
        }
    }
    sum
}

/// `int x dy` along the straight segment from `a` to `b`.
fn green_line(a: Point2, b: Point2) -> f64 {
    0.5 * (a.x + b.x) * (b.y - a.y)
}

/// The Bezier of `c` (weights `w`) at `s` and its derivative: `(x, y, dx/ds, dy/ds)`.
fn bezier_at(c: &[Point2], w: &[f64], s: f64) -> (f64, f64, f64, f64) {
    let n = c.len() - 1;
    let binom =
        |k: usize| -> f64 { (0..k).fold(1.0, |acc, i| acc * (n - i) as f64 / (i + 1) as f64) };
    let pow = |x: f64, e: usize| (0..e).fold(1.0, |acc, _| acc * x);
    let b = |k: usize, t: f64| binom(k) * pow(t, k) * pow(1.0 - t, n - k);
    let at = |t: f64| {
        let (mut x, mut y, mut d) = (0.0, 0.0, 0.0);
        for (k, (q, wk)) in c.iter().zip(w).enumerate() {
            let bk = b(k, t) * wk;
            x += bk * q.x;
            y += bk * q.y;
            d += bk;
        }
        (x / d, y / d)
    };
    let e = 1e-6;
    let ((x0, y0), (x1, y1), (x, y)) = (at(s - e), at(s + e), at(s));
    // the derivative by a central difference (error `e^2` times the third derivative, below
    // `1e-11` here)
    (x, y, (x1 - x0) / (2.0 * e), (y1 - y0) / (2.0 * e))
}

/// One straight rail from `(4, 0, 0)` at slope `0.1` scales the section by `s(z)` along 10 up
/// z: the volume `A L (1 + k + k^2) / 3`, `k = 5 / 4`, `A` the profile's area by Green.
fn scaled_volume(segments: Vec<Segment>, area: f64) {
    let frame = railed(p(4.0, 0.0, 0.0), p(5.0, 0.0, L), RailFit::Scale);
    let r = region(segments, Vec::new());
    let made = sweep(&r, &base(), &up(L), &frame, &mut PlainCx::new().cx(&doc())).unwrap();
    assert_closed(&made.body);
    let k = 1.25;
    assert_rel(
        measure(&made.body).volume,
        area * L * (1.0 + k + k * k) / 3.0,
        1e-9,
        "scaled curved profile",
    );
    assert_eq!(made.faces.basis, SKIN);
    assert_eq!(
        made.faces.walls[0][0].len(),
        r.outer().segments().len(),
        "a wall per profile segment"
    );
}

/// The pin's controlled sweep takes any profile curve's affine image (`build`: each
/// curve's `affine_image` at every station); scx carried only lines, arcs and circles. A
/// D of a cubic Bezier closed by a line, scaled by a diverging rail.
#[test]
fn a_cubic_profile_is_scaled_by_a_rail() {
    let q = Point2::new;
    let c = [q(1.0, 0.0), q(0.8, 1.5), q(-0.6, 1.5), q(-1.0, 0.0)];
    let segments = vec![
        Segment::cubic(c[0], c[1], c[2], c[3]),
        Segment::line(c[3], c[0]),
    ];
    let area = green(|s| bezier_at(&c, &[1.0; 4], s)) + green_line(c[3], c[0]);
    scaled_volume(segments, area);
}

/// A hyperbola's arc (a held conic, weight 2) and a quartic Bezier closed by lines, each
/// scaled by the diverging rail: their images keep their weights and are exact.
#[test]
fn conic_and_quartic_profiles_are_scaled_by_a_rail() {
    let q = Point2::new;
    let (a, apex, b) = (q(1.0, 0.0), q(0.0, 2.0), q(-1.0, 0.0));
    let conic = vec![
        Segment::rational(a, apex, b, 2.0).unwrap(),
        Segment::line(b, a),
    ];
    let area = green(|s| bezier_at(&[a, apex, b], &[1.0, 2.0, 1.0], s)) + green_line(b, a);
    scaled_volume(conic, area);
    let c = [
        q(1.0, 0.0),
        q(0.9, 1.0),
        q(0.2, 1.8),
        q(-0.7, 1.2),
        q(-1.0, 0.0),
    ];
    let quartic = vec![Segment::bezier(&c).unwrap(), Segment::line(c[4], c[0])];
    let area = green(|s| bezier_at(&c, &[1.0; 5], s)) + green_line(c[4], c[0]);
    scaled_volume(quartic, area);
}

/// A half ellipse (semi-axes 2 along x, 1 along y) closed by its diameter, stretched across
/// only by a rail at slope `0.1` from `(4, 0, 0)`: x scales by `s(z) = 1 + 0.1 z / 4`, the
/// area `pi s` linear in z, the volume `pi L (1 + k) / 2`. The image of the ellipse arc under
/// the stretch is an ellipse arc (its principal axes found anew where the stretch is not
/// along them).
#[test]
fn a_stretching_rail_carries_an_ellipse_arc() {
    let q = Point2::new;
    let half = |major: Vec2, ratio: f64| {
        let (a, b) = (q(major.x, major.y), q(-major.x, -major.y));
        vec![
            Segment::ellipse(q(0.0, 0.0), major, ratio, [a, b], Sense::Forward),
            Segment::line(b, a),
        ]
    };
    let frame = railed(p(4.0, 0.0, 0.0), p(5.0, 0.0, L), RailFit::Stretch);
    let k = 1.25;
    // along the stretch's axes, then turned 30 degrees off them (same ellipse, same area)
    let (c, s) = (fmath::cos(PI / 6.0), fmath::sin(PI / 6.0));
    for major in [Vec2::new(2.0, 0.0), Vec2::new(2.0 * c, 2.0 * s)] {
        let r = region(half(major, 0.5), Vec::new());
        let made = sweep(&r, &base(), &up(L), &frame, &mut PlainCx::new().cx(&doc())).unwrap();
        assert_closed(&made.body);
        assert_rel(
            measure(&made.body).volume,
            PI * L * (1.0 + k) / 2.0,
            1e-9,
            "stretched half ellipse",
        );
        assert_eq!(made.faces.basis, SKIN);
    }
}

/// A profile of two cubics, each the other turned a half turn about the origin (so the
/// centroid is the origin), along one and a half turns of the helix of radius 10 rising
/// `5 / 2 pi` per radian: the volume is the area times the helix's length (Pappus), held to
/// `1e-9` as the disc's (the skin owes its bound between the stations).
#[test]
fn a_cubic_profile_along_a_helix_has_pappus_s_volume() {
    let (a, b, angle) = (10.0, 5.0 / TAU, 1.5 * TAU);
    let (h, plane) = helix(a, b, angle);
    let q = Point2::new;
    let c = [q(1.0, 0.0), q(0.8, 1.5), q(-0.6, 1.5), q(-1.0, 0.0)];
    let turned: Vec<Point2> = c.iter().map(|p| q(-p.x, -p.y)).collect();
    let segments = vec![
        Segment::cubic(c[0], c[1], c[2], c[3]),
        Segment::cubic(turned[0], turned[1], turned[2], turned[3]),
    ];
    let area = 2.0 * green(|s| bezier_at(&c, &[1.0; 4], s));
    let r = region(segments, Vec::new());
    let made = sweep(
        &r,
        &plane,
        &h,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_closed(&made.body);
    let length = angle * fmath::hypot(a, b);
    assert_rel(
        measure(&made.body).volume,
        area * length,
        1e-9,
        "helical cubic sweep",
    );
    assert_eq!(made.faces.basis, SKIN);
}
