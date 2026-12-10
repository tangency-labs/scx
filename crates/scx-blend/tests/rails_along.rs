// Written for solidcorex. Apache-2.0.
//! Rails that lie on each other part of the way (row `PF833`, tangency-labs/solidcraft#19502):
//! a wall 1 thick on a plate, both long edges of its end blended by half its thickness. The
//! lower blend ends on the plate and the upper runs on over it, so its rail is two edges: one
//! both blends share, and one of its own on the plate's front.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Contacts, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_testkit::relations::{self as rel, Outcome};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn made(segments: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let region = Region::new(segments, vec![], Document::default().resolution()).unwrap();
    with_cx(|cx| extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), cx))
        .unwrap()
        .body
}

/// The box `x0..x1` by `0..20`.
fn slab(x0: f64, x1: f64, z0: f64, z1: f64) -> Brep {
    let p = [[x0, 0.0], [x1, 0.0], [x1, 20.0], [x0, 20.0]].map(|[x, y]| Point2::new(x, y));
    let sides = (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect();
    made(sides, z0, z1)
}

const INNER: f64 = 20.0;
const OUTER: f64 = 30.0;

/// The ring sector between radii 20 and 30, from angle `a` to `b`.
fn sector(a: f64, b: f64, z0: f64, z1: f64) -> Brep {
    let at = |r: f64, t: f64| Point2::new(r * fmath::cos(t), r * fmath::sin(t));
    let arc = |r, s, e, sense| Segment::Arc {
        centre: Point2::new(0.0, 0.0),
        start: at(r, s),
        end: at(r, e),
        sense,
    };
    made(
        vec![
            arc(OUTER, a, b, Sense::Forward),
            Segment::line(at(OUTER, b), at(INNER, b)),
            arc(INNER, b, a, Sense::Reversed),
            Segment::line(at(INNER, a), at(OUTER, a)),
        ],
        z0,
        z1,
    )
}

fn joined(wall: Brep, plates: Vec<Brep>) -> Brep {
    plates.into_iter().fold(wall, |b, p| {
        with_cx(|cx| boolean(&b, &p, BooleanOp::Union, cx))
            .unwrap()
            .body
    })
}

/// The edges at height 10 and at 9 all of whose points `on` takes.
fn picks(b: &Brep, on: impl Fn(Point3) -> bool) -> [EdgeId; 2] {
    [10.0, 9.0].map(|z| {
        let got: Vec<EdgeId> = b
            .edges()
            .filter(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                (0..=8).all(|i| {
                    let p = curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
                    (p.z - z).abs() < 1e-9 && on(p)
                })
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(got.len(), 1, "at {z}");
        got[0]
    })
}

fn ask(edges: &[EdgeId], size: f64, section: Section) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(size)),
        section,
    }
}

fn blended(b: &Brep, asks: &[BlendAsk]) -> Result<Brep, String> {
    with_cx(|cx| blend(b, asks, cx))
        .map(|d| d.done.body)
        .map_err(|e| format!("{e:?}"))
}

fn vol(b: &Brep) -> f64 {
    vol_within(b, 1e-12)
}

fn vol_within(b: &Brep, rel: f64) -> f64 {
    let rel = RelAccuracy::new(rel).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(b, rel, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// `b` has `want` and nothing wrong with it. The two blends' rails meet (they run together),
/// so the band test reads them at samples (row PF1970): the build may owe `RailBand`, and
/// nothing else.
fn sound(case: &str, b: &Brep, want: f64) {
    sound_owing(case, b, want, Some(Owed::RailBand));
}

/// [`sound`], but where `owed` is named the build may owe it and nothing else.
fn sound_owing(case: &str, b: &Brep, want: f64, owed: Option<Owed>) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{case}: {report:?}");
    assert!(report.undecided.is_empty(), "{case}: {report:?}");
    with_cx(|cx| scx_check::contract(b, cx, Contacts::Refused)).unwrap();
    assert!(
        sampled_warnings(b)
            .iter()
            .all(|w| matches!(w.kind, WarningKind::Sampled { owed: o } if Some(o) == owed)),
        "{case}"
    );
    let got = vol(b);
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{case}: {got}, not {want}"
    );
}

/// The lengths of the edges at height 9.5 whose ends are both there, in increasing order.
fn along(b: &Brep) -> Vec<f64> {
    let mut got: Vec<f64> = b
        .edges()
        .filter(|e| {
            e.ends()
                .iter()
                .all(|v| (b.vertex(*v).unwrap().point().z - 9.5).abs() < 1e-9)
        })
        .map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!("a collapsed edge");
            };
            let p = |i: i32| curve.point(interval.min() + interval.length() * f64::from(i) / 1e3);
            (0..1000).map(|i| (p(i + 1) - p(i)).length()).sum()
        })
        .collect();
    got.sort_by(f64::total_cmp);
    got
}

fn assert_lengths(case: &str, b: &Brep, want: [f64; 2]) {
    let got = along(b);
    assert_eq!(got.len(), 2, "{case}: {got:?}");
    for (g, w) in got.iter().zip(want) {
        assert!((g - w).abs() < 1e-5, "{case}: {got:?}");
    }
}

/// What a section takes: the area of the corner between a quarter circle of radius `r` and its
/// tangents, or of the chamfer's triangle, and its moment about one of the sides.
fn corner(section: Section, r: f64) -> (f64, f64) {
    match section {
        Section::Chord => (0.5 * r * r, r * r * r / 6.0),
        _ => ((1.0 - PI / 4.0) * r * r, (5.0 / 6.0 - PI / 4.0) * r * r * r),
    }
}

#[test]
fn the_longer_of_two_straight_rails_is_split_where_the_shorter_ends() {
    let body = joined(slab(0.0, 50.0, 9.0, 10.0), vec![slab(-1.0, 0.0, 0.0, 10.0)]);
    let mut edges = picks(&body, |p| p.y.abs() < 1e-9);
    for section in [Section::Circle, Section::Chord] {
        let want = 1200.0 - corner(section, 0.5).0 * 101.0;
        for order in ["upper first", "lower first"] {
            let case = format!("{section:?}, {order}");
            let b = blended(&body, &[ask(&edges, 0.5, section)]).unwrap();
            sound(&case, &b, want);
            assert_lengths(&case, &b, [1.0, 50.0]);
            edges.reverse();
        }
        for map in [rel::turned(), rel::mirrored()] {
            let out = rel::equivariant(&body, &map, |b, m| {
                blended(b, &[ask(&edges, 0.5 * m.scale, section)])
            });
            assert!(matches!(out, Outcome::Holds), "{}: {out:?}", map.name);
        }
    }
}

/// The wall bent round: the blends' rails are arcs of one circle on its outer cylinder. A
/// section of area `A` and moment `M` takes `A R - M` for each radian.
#[test]
fn the_longer_of_two_arcs_is_split_where_the_shorter_ends() {
    let (plate, wall) = (0.1, 1.2);
    let body = joined(
        sector(0.0, wall, 9.0, 10.0),
        vec![sector(-plate, 0.0, 0.0, 10.0)],
    );
    let mut edges = picks(&body, |p| (fmath::hypot(p.x, p.y) - OUTER).abs() < 1e-9);
    let flat = 0.5 * (OUTER * OUTER - INNER * INNER);
    for section in [Section::Circle, Section::Chord] {
        let (a, m) = corner(section, 0.5);
        let want = flat * (wall + 10.0 * plate) - (a * OUTER - m) * (2.0 * wall + plate);
        for order in ["upper first", "lower first"] {
            let case = format!("{section:?}, {order}");
            let b = blended(&body, &[ask(&edges, 0.5, section)]).unwrap();
            sound(&case, &b, want);
            assert_lengths(&case, &b, [OUTER * plate, OUTER * wall]);
            edges.reverse();
        }
    }
}

/// The faces all of whose vertices lie on the outer cylinder: the plates' fronts.
fn fronts(b: &Brep) -> usize {
    b.faces()
        .filter(|f| {
            f.record().loops.iter().flat_map(|l| &l.uses).all(|u| {
                b.edge(u.edge).unwrap().ends().iter().all(|v| {
                    let p = b.vertex(*v).unwrap().point();
                    (fmath::hypot(p.x, p.y) - OUTER).abs() < 1e-9
                })
            })
        })
        .count()
}

/// A plate at each end: the rails run together in the middle of the front, which falls in two
/// without the stretch. On the straight wall each blend's region is taken away by a Boolean,
/// which splits the first one's rail. The bent wall's rounds are written into the body: the front
/// is parted into the two plates' fronts on the one cylinder, and the stretch is one edge between
/// the two blends (row `PF972`), as in the pin's result.
#[test]
fn rails_that_run_together_in_the_middle_of_a_face() {
    let straight = joined(
        slab(0.0, 50.0, 9.0, 10.0),
        vec![slab(-1.0, 0.0, 0.0, 10.0), slab(50.0, 51.0, 0.0, 10.0)],
    );
    let (plate, wall) = (0.1, 1.2);
    let bent = joined(
        sector(0.0, wall, 9.0, 10.0),
        vec![
            sector(-plate, 0.0, 0.0, 10.0),
            sector(wall, wall + plate, 0.0, 10.0),
        ],
    );
    let flat = 0.5 * (OUTER * OUTER - INNER * INNER);
    let mut edges = picks(&bent, |p| (fmath::hypot(p.x, p.y) - OUTER).abs() < 1e-9);
    for section in [Section::Circle, Section::Chord] {
        let ask_straight = picks(&straight, |p| p.y.abs() < 1e-9);
        let b = blended(&straight, &[ask(&ask_straight, 0.5, section)]).unwrap();
        sound("straight", &b, 1400.0 - corner(section, 0.5).0 * 102.0);
        for r in [0.25, 0.5] {
            let (a, m) = corner(section, r);
            let want = flat * (wall + 20.0 * plate) - (a * OUTER - m) * (2.0 * wall + 2.0 * plate);
            for order in ["upper first", "lower first"] {
                let case = format!("bent, {section:?}, r {r}, {order}");
                let b = blended(&bent, &[ask(&edges, r, section)]).unwrap();
                // the two rails lie apart on the front at r 0.25 and run together at r 0.5:
                // either way the band test reads them at samples (rows PF1940, PF1970)
                sound_owing(&case, &b, want, Some(Owed::RailBand));
                if r == 0.5 {
                    assert_eq!(fronts(&b), 2, "{case}");
                    let got = along(&b);
                    let want = [OUTER * plate, OUTER * plate, OUTER * wall];
                    assert_eq!(got.len(), 3, "{case}: {got:?}");
                    for (g, w) in got.iter().zip(want) {
                        assert!((g - w).abs() < 1e-5, "{case}: {got:?}");
                    }
                }
                edges.reverse();
            }
        }
    }
}

/// The outer and inner ellipses' semi-axes along y, against those along x.
const RATIO: f64 = 0.8;

/// The ring sector between the ellipses of semi-axes 20 and 30 along x, `RATIO` of that along
/// y, from parameter `a` to `b`.
fn elliptic_sector(a: f64, b: f64, z0: f64, z1: f64) -> Brep {
    let at = |r: f64, t: f64| Point2::new(r * fmath::cos(t), RATIO * r * fmath::sin(t));
    let arc = |r: f64, s, e, sense| Segment::Ellipse {
        centre: Point2::new(0.0, 0.0),
        major: scx_num::vector2d::Vec2::new(r, 0.0),
        ratio: RATIO,
        start: at(r, s),
        end: at(r, e),
        sense,
    };
    made(
        vec![
            arc(OUTER, a, b, Sense::Forward),
            Segment::line(at(OUTER, b), at(INNER, b)),
            arc(INNER, b, a, Sense::Reversed),
            Segment::line(at(INNER, a), at(OUTER, a)),
        ],
        z0,
        z1,
    )
}

/// The length of the outer ellipse from parameter `a` to `b`, and the angle its normal
/// turns through, both for `-π/2 <= a < b <= π/2`.
fn outer_run(a: f64, b: f64) -> (f64, f64) {
    let speed = |t: f64| OUTER * fmath::hypot(fmath::sin(t), RATIO * fmath::cos(t));
    let n = 20_000;
    let h = (b - a) / f64::from(n);
    let simpson: f64 = (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * speed(a + h * f64::from(i))
        })
        .sum();
    let normal = |t: f64| fmath::atan2(fmath::sin(t) / RATIO, fmath::cos(t));
    (simpson * h / 3.0, normal(b) - normal(a))
}

/// The wall bent on an ellipse (row `PF959`): the blends' rails are arcs of one ellipse on its
/// outer elliptic cylinder, and the longer is split where the shorter ends, as for arcs of one
/// circle. The body is one extrusion with a step cut from under the wall, so the front is one
/// face: a union of the wall and the plate would leave two spline faces of one surface apart,
/// as the pin's Boolean does. The ends lie on the ellipse's axes, square to it, and a section
/// of area `A` and moment `M` takes `A L - M φ` along a run of length `L` whose normal turns
/// by `φ`.
#[test]
fn the_longer_of_two_elliptic_arcs_is_split_where_the_shorter_ends() {
    let (plate, wall) = (FRAC_PI_2, FRAC_PI_2);
    // the step under the wall: the quarter x, y >= 0 (parameters 0 to π/2) below 9
    let quarter =
        [[-1.0, 0.0], [40.0, 0.0], [40.0, 40.0], [-1.0, 40.0]].map(|[x, y]| Point2::new(x, y));
    let step = made(
        (0..4)
            .map(|i| Segment::line(quarter[i], quarter[(i + 1) % 4]))
            .collect(),
        -1.0,
        9.0,
    );
    let body = with_cx(|cx| {
        boolean(
            &elliptic_sector(-plate, wall, 0.0, 10.0),
            &step,
            BooleanOp::Subtract,
            cx,
        )
    })
    .unwrap()
    .body;
    // the edge at 9 is the cut's intersection spline, a little off the ellipse
    let mut edges = picks(&body, |p| {
        (fmath::hypot(p.x / OUTER, p.y / (RATIO * OUTER)) - 1.0).abs() < 1e-8
    });
    let flat = 0.5 * RATIO * (OUTER * OUTER - INNER * INNER);
    let ((l_plate, t_plate), (l_wall, t_wall)) = (outer_run(-plate, 0.0), outer_run(0.0, wall));
    for section in [Section::Circle, Section::Chord] {
        let (a, m) = corner(section, 0.5);
        let want = flat * (wall + 10.0 * plate) - a * (2.0 * l_wall + l_plate)
            + m * (2.0 * t_wall + t_plate);
        for order in ["upper first", "lower first"] {
            let case = format!("{section:?}, {order}");
            let b = blended(&body, &[ask(&edges, 0.5, section)]).unwrap();
            // the rounds are procedural, which the check leaves undecided against the rest
            let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full)).unwrap();
            assert!(report.list.is_empty(), "{case}: {report:?}");
            assert_eq!(report.class, scx_check::Class::Solid, "{case}");
            with_cx(|cx| scx_check::contract(&b, cx, Contacts::Refused)).unwrap();
            let got = vol_within(&b, 1e-10);
            // the chords are fitted nets, each within the approximation tolerance (5e-6) of
            // its round over about 90 mm² of face: 4.5e-4 mm³, 1.3e-7 of the volume, is all
            // the truth is known to (the rails' Taylor-form certificates, row PF2589, laid
            // other nets within it: 1.9e-9 off `want`, de Boor's 4.6e-10); the circles' are
            // exact
            let bar = match section {
                Section::Chord => 1.3e-7,
                _ => 1e-9,
            };
            assert!(
                (got - want).abs() <= bar * want,
                "{case}: {got}, not {want}"
            );
            assert_lengths(&case, &b, [l_plate, l_wall]);
            edges.reverse();
        }
    }
}
