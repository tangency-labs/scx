// Written for solidcorex. Apache-2.0.
//! The fillet scenarios of the pin move's table PM1-8c-b (research 80 `PM1-8c as built`,
//! row `PF117`): each pin fix's truth case, graded by closed form where there is one.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, Imprint, boolean, imprint, split_faces};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::loft::{Loft, Section as LoftSection, loft};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};
use scx_surface::blend::{Fullness, Section, SmoothOrder};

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
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn surface_area(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-12).unwrap(),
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

fn sound(case: &str, b: &Brep) {
    assert_eq!(class(b), Class::Solid, "{case}");
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The box from `o` of size `s`.
fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    scx_make::block(
        &frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        s.map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The upright cylinder of radius `r` and height `h` on `o`, its seam toward `seam` degrees
/// about z from x.
fn cylinder(o: [f64; 3], r: f64, h: f64, seam: f64) -> Brep {
    let (s, c) = fmath::sin_cos(seam.to_radians());
    scx_make::cylinder(
        &frame(o, [0.0, 0.0, 1.0], [c, s, 0.0]),
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

fn ask(edges: Vec<EdgeId>, r: f64, section: Section) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section,
    }
}

fn run(b: &Brep, asks: &[BlendAsk]) -> Result<Brep, InsertError> {
    with_cx(|cx| blend(b, asks, cx)).map(|d| d.done.body)
}

fn round(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Brep, InsertError> {
    run(b, &[ask(edges, r, Section::Circle)])
}

/// The edge of `b` through `p`: a sample of its curve within half a step of `p`, `p` not at
/// either end.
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

fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: u32) -> f64 {
    let h = (b - a) / f64::from(n);
    let mut sum = f(a) + f(b);
    for i in 1..n {
        sum += if i % 2 == 1 { 4.0 } else { 2.0 } * f(a + f64::from(i) * h);
    }
    sum * h / 3.0
}

// ------------------------------------------------------------------- #25646

/// A slot of width 9, its arc centres 20 apart along y, in the plane z = `z` with its centre
/// line at x = `x`.
fn slot_section(x: f64, z: f64) -> LoftSection {
    let p = Point2::new;
    let arc = |cy: f64, from: f64| Segment::Arc {
        centre: p(0.0, cy),
        start: p(4.5 * from, cy),
        end: p(-4.5 * from, cy),
        sense: Sense::Forward,
    };
    LoftSection::new(
        frame([x, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        vec![
            arc(10.0, 1.0),
            Segment::line(p(-4.5, 10.0), p(-4.5, -10.0)),
            arc(-10.0, -1.0),
            Segment::line(p(4.5, -10.0), p(4.5, 10.0)),
        ],
    )
}

/// The leaning slot of #25646: a slot of width 9 at z = 0 lofted to the same slot 98.67
/// along x at z = 40, and its top end arc's middle edge.
fn leaning_slot() -> (Brep, EdgeId, f64) {
    let lean = 98.67;
    let b = loft(
        &[slot_section(0.0, 0.0), slot_section(lean, 40.0)],
        &Loft::new(),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let arc = edge_at(&b, [lean, 14.5, 40.0]);
    (b, arc, lean)
}

/// #25646 (#12030): a round on the end arc of a leaning slot. Each end wall of the loft is an
/// oblique cylinder whose rulings rise atan(40 / 98.67) from the top. Square to its rulings
/// the wall is a half ellipse whose tip radius is 4.5 sin^2 of that slope,
/// 4.5 * 1600 / (1600 + 98.67^2) = 0.635158: no ball wider than it fits along the top arc. Asked
/// above it, the round is refused before the march naming that radius less the fit margin, as
/// the pin's `NoRoom` (`OffsetCollapses`: the wall, a procedural face as wide as the ball
/// along part of the arc, the pin's `ball_zone_open_at_an_end` and its #2652 cap, blend-ball2
/// slice 2).
#[test]
fn a_round_on_a_leaning_slot_s_end_arc_names_the_wall_s_tip_radius() {
    let (b, arc, lean) = leaning_slot();
    let tip = 4.5 * 1600.0 / (1600.0 + lean * lean);
    let margin = 1000.0 * Document::default().resolution().zone().mm();
    for r in [2.0, 1.5, 1.2, 0.8, 0.7] {
        let err = round(&b, vec![arc], r).unwrap_err();
        let InsertError::Plan(scx_blend::PlanError::Trace {
            cause: scx_blend::TraceError::OffsetCollapses { fits, .. },
            ..
        }) = err
        else {
            panic!("r {r}: {err:?}");
        };
        assert!(
            (fits - (tip - margin)).abs() <= 1e-9,
            "r {r}: named {fits}, tip {tip} less the fit margin"
        );
    }
}

/// The pin's same test goes on to build the size it names (#25646): that size, less the fit
/// margin, rounds the arc. The arc's rail on the end wall (a loft's rational net, an extrusion
/// to within rounding) crosses the smooth ruling onto the side wall, a double root the NURBS
/// system cannot prove: it is read across the ruling's fence, the plane through it holding
/// the wall's normal there (row PF117, `leave::fence`). The ruling lies in the arc's End plane
/// at its tangent vertex, so the End's cap cuts the rail there and nothing rolls on.
#[test]
fn a_round_on_a_leaning_slot_s_end_arc_builds_below_the_tip_radius() {
    let (b, arc, lean) = leaning_slot();
    let tip = 4.5 * 1600.0 / (1600.0 + lean * lean);
    let before = vol(&b);
    let margin = 1000.0 * Document::default().resolution().zone().mm();
    let made = round(&b, vec![arc], tip - margin).unwrap();
    sound("the named size", &made);
    assert!(vol(&made) < before);
}

// ------------------------------------------------------------------- #25477

/// The twelve edges of the box from the origin to `size`, by their midpoints.
fn box_edges(b: &Brep, size: [f64; 3]) -> Vec<EdgeId> {
    let [x, y, z] = size;
    let mut points = Vec::new();
    for (v, w) in [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)] {
        points.push([x / 2.0, v * y, w * z]);
        points.push([v * x, y / 2.0, w * z]);
        points.push([v * x, w * y, z / 2.0]);
    }
    points.into_iter().map(|p| edge_at(b, p)).collect()
}

/// #25477 (#23551): a plate, all twelve edges rounded at half its thickness, is the rectangle
/// at its mid-plane (less the radius all round) swelled by the radius. By Steiner's formula
/// for a rectangle of area A and perimeter P swelled by r the volume is 2 r A + P pi r^2 / 2 +
/// 4 pi r^3 / 3 and the area 2 A + P pi r + 4 pi r^2. It holds with the thickness along each
/// axis and in either order of the edges; just under the full round, r 2.99 builds.
#[test]
fn a_plate_s_twelve_edges_at_half_its_thickness_are_a_full_round() {
    let plates: [([f64; 3], f64, usize); 4] = [
        ([40.0, 30.0, 6.0], 3.0, 2),
        ([50.0, 20.0, 4.0], 2.0, 2),
        ([6.0, 40.0, 30.0], 3.0, 0),
        ([40.0, 6.0, 30.0], 3.0, 1),
    ];
    for (size, r, thin) in plates {
        for reversed in [false, true] {
            let case = format!("{size:?} r {r}, reversed {reversed}");
            let b = block([0.0; 3], size);
            let mut edges = box_edges(&b, size);
            if reversed {
                edges.reverse();
            }
            let made = round(&b, edges, r).unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &made);
            assert_eq!(made.faces().len(), 18, "{case}");
            // built by the pin's two turns after the blend's refusal: it owes that retry
            assert!(retried(&made), "{case}");
            let [a, c] = match thin {
                0 => [size[1], size[2]],
                1 => [size[0], size[2]],
                _ => [size[0], size[1]],
            };
            let (inner, perimeter) = ((a - 2.0 * r) * (c - 2.0 * r), 2.0 * (a + c - 4.0 * r));
            let want = 2.0 * r * inner + perimeter * PI * r * r / 2.0 + 4.0 * PI * r * r * r / 3.0;
            assert!(
                rel(vol(&made), want) < 1e-9,
                "{case}: volume {} vs {want}",
                vol(&made)
            );
            let want = 2.0 * inner + perimeter * PI * r + 4.0 * PI * r * r;
            let got = surface_area(&made);
            assert!(rel(got, want) < 1e-9, "{case}: area {got} vs {want}");
        }
    }
    let size = [40.0, 30.0, 6.0];
    let b = block([0.0; 3], size);
    let under = round(&b, box_edges(&b, size), 2.99).unwrap();
    sound("r 2.99", &under);
    assert!(!retried(&under), "r 2.99 builds at once");
}

/// Whether `b` records the pin's retry (`Owed::PinRetry`) on some entity.
fn retried(b: &Brep) -> bool {
    let kind = scx_brep::op::WarningKind::Sampled {
        owed: scx_num::cert::Owed::PinRetry,
    };
    scx_brep::op::sampled_warnings(b)
        .iter()
        .any(|w| w.kind == kind)
}

/// The two turns are for a plate's full round only: past it, on a cube or bar whose faces
/// would become a point or a line (a corner of two short edges), as a chamfer, with the
/// uprights at another radius, and on an L plate (a concave corner), the request stays refused.
#[test]
fn what_is_not_a_plate_s_full_round_stays_refused() {
    let plate = [40.0, 30.0, 6.0];
    for (case, size, r) in [
        ("plate r 3.01", plate, 3.01),
        ("cube 6 r 3", [6.0, 6.0, 6.0], 3.0),
        ("bar 6 x 6 x 40 r 3", [6.0, 6.0, 40.0], 3.0),
    ] {
        let b = block([0.0; 3], size);
        assert!(round(&b, box_edges(&b, size), r).is_err(), "{case}");
    }
    let b = block([0.0; 3], plate);
    let edges = box_edges(&b, plate);
    let chamfer = BlendAsk {
        edges: edges.clone(),
        size: Size::Chamfer(Chamfer::Equal(mm(3.0))),
        section: Section::Chord,
    };
    assert!(run(&b, &[chamfer]).is_err(), "plate chamfer 3");
    // box_edges lists the uprights third in each group of three
    let (uprights, rest): (Vec<_>, Vec<_>) =
        edges.iter().enumerate().partition(|(i, _)| i % 3 == 2);
    let only = |v: Vec<(usize, &EdgeId)>| v.into_iter().map(|(_, e)| *e).collect::<Vec<_>>();
    let asks = [
        ask(only(rest), 3.0, Section::Circle),
        ask(only(uprights), 2.0, Section::Circle),
    ];
    assert!(run(&b, &asks).is_err(), "plate uprights r 2");
    let l = op(
        &b,
        &block([20.0, 15.0, -1.0], [21.0, 16.0, 8.0]),
        BooleanOp::Subtract,
    );
    let all: Vec<EdgeId> = l.edges().map(scx_brep::Edge::id).collect();
    assert!(round(&l, all, 3.0).is_err(), "L plate r 3");
}

// ------------------------------------------------------------------- #23930

/// #23833's plate: an 80 x 50 x 8 plate with a 30 x 8 pocket 5 deep along x, and a round
/// boss of radius 6 on the pocket's end wall at x = `wall` (+-15), from z = 2 to 8, its seam
/// at `seam` degrees about its axis. Returns the plate and the edges of the pocket's floor
/// loop at z = 3.
fn pocket_with_boss(wall: f64, seam: f64) -> (Brep, Vec<EdgeId>) {
    let plate = block([-40.0, -25.0, 0.0], [80.0, 50.0, 8.0]);
    let pocket = block([-15.0, -4.0, 3.0], [30.0, 8.0, 8.0]);
    let b = op(&plate, &pocket, BooleanOp::Subtract);
    let b = op(
        &b,
        &cylinder([wall, 0.0, 2.0], 6.0, 6.0, seam),
        BooleanOp::Union,
    );
    let mut picks = vec![
        edge_at(&b, [-wall, 0.0, 3.0]),
        edge_at(&b, [0.0, 4.0, 3.0]),
        edge_at(&b, [0.0, -4.0, 3.0]),
    ];
    let corner = fmath::asin(4.0 / 6.0).to_degrees();
    let toward = -wall.signum();
    let mut a = -corner + 0.5;
    while a < corner {
        let (s, c) = fmath::sin_cos(a.to_radians());
        let e = edge_at(&b, [wall + toward * 6.0 * c, 6.0 * s, 3.0]);
        if !picks.contains(&e) {
            picks.push(e);
        }
        a += 1.0;
    }
    (b, picks)
}

/// #23930 (#23833): the floor of a pocket with a round boss on its end wall, rounded r 1.5.
/// With the boss's seam inside the pocket at 35.13 degrees, 6.68 degrees short of the
/// pocket's corner on the boss, the seam splits the boss's floor edge and the piece between
/// the seam and the corner is 0.70 mm long, shorter than the round. The seam is only the
/// cylinder's parametrisation: the round builds as with the seam in the wall, and every case
/// (seam inside, at 0, in the wall, and the mirror image) adds the same volume. In scx an
/// edge runs across its face's seam with no vertex there, so the floor loop is four edges in
/// every case (the pin's five, with the seam's split, are its parametrisation).
#[test]
fn a_pocket_floor_round_past_a_boss_s_seam_builds_like_its_mirror_image() {
    let r = 1.5;
    let mut added = Vec::new();
    for (wall, seam) in [
        (-15.0, 35.13),
        (-15.0, 0.0),
        (-15.0, 180.0),
        (15.0, 180.0 - 35.13),
    ] {
        let case = format!("the boss on x = {wall}, its seam at {seam} degrees");
        let (b, picks) = pocket_with_boss(wall, seam);
        assert_eq!(picks.len(), 4, "{case}: the floor loop's edges");
        let before = vol(&b);
        let made = round(&b, picks, r).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        sound(&case, &made);
        added.push((case, vol(&made) - before));
    }
    let (_, first) = &added[0];
    for (case, v) in &added {
        assert!(
            (v - first).abs() <= 1e-7,
            "{case}: adds {v}, the first {first}"
        );
    }
}

// ------------------------------------------------------------------- #25373

/// The order-2 section of radius `r` between two square planes at thumbweight `w`, at `t`:
/// its distances from the two planes.
fn gn_section(r: f64, w: f64, t: f64) -> (f64, f64) {
    let f = fmath::powi(1.0 - t, 3) / (fmath::powi(1.0 - t, 3) + fmath::powi(t, 3));
    let p1 = t / (1.0 - w + w * t);
    let p2 = t * (1.0 - w) / (1.0 - w * t);
    (f * r * (1.0 - p1), (1.0 - f) * r * p2)
}

/// The integral of `weight(x)` over the area between that section and the planes.
fn under_gn_section(r: f64, w: f64, n: u32, weight: impl Fn(f64) -> f64) -> f64 {
    const D: f64 = 1e-5;
    let h = 1.0 / f64::from(n);
    let mut sum = 0.0;
    for i in 0..=n {
        let t = f64::from(i) * h;
        let (a, b) = ((t - D).max(0.0), (t + D).min(1.0));
        let dx = (gn_section(r, w, b).0 - gn_section(r, w, a).0) / (b - a);
        let (x, z) = gn_section(r, w, t);
        let c = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        sum -= c * z * weight(x) * dx;
    }
    sum * h / 3.0
}

/// The thumbweight at which the section leaves the circle's area, `1 - PI / 4` at r 1.
fn equal_area_thumbweight() -> f64 {
    let (mut lo, mut hi) = (-5.0, 0.9);
    for _ in 0..60 {
        let w = 0.5 * (lo + hi);
        if under_gn_section(1.0, w, 2000, |_| 1.0) > 1.0 - PI / 4.0 {
            lo = w;
        } else {
            hi = w;
        }
    }
    0.5 * (lo + hi)
}

/// The cylinder of radius `rc` and height `h` less the box `corner` + `size`, the notch's
/// inside edge (at `edge`) rounded with the G2 section of radius `r`: valid, and its volume.
fn notch_round(
    case: &str,
    rc: f64,
    h: f64,
    corner: [f64; 3],
    size: [f64; 3],
    edge: [f64; 3],
    r: f64,
) -> f64 {
    let b = op(
        &cylinder([0.0; 3], rc, h, 0.0),
        &block(corner, size),
        BooleanOp::Subtract,
    );
    let e = edge_at(&b, edge);
    let g2 = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    };
    let made = run(&b, &[ask(vec![e], r, g2)]).unwrap_or_else(|e| panic!("{case}: {e:?}"));
    sound(case, &made);
    vol(&made)
}

/// #25373 (#21178): a G2 round of a notch's inside edge in a cylinder R 9.5 x 30, notched 4
/// deep at its head or its foot by a box from x = 5, at r 0.9, 1, 1.5 and 2.5. The volume is
/// the cylinder's less the circular segment the notch takes over its height, plus the
/// integral of the section times the cylinder's chord at each distance from the notch's
/// wall; head and foot are mirror images. The bound is relative 1e-8: a circle-section round
/// of the same edge misses its closed form by up to 7e-5 mm^3 (the end trim on the cylinder),
/// so the G2 section is held to that, not to the section's own exactness.
#[test]
fn a_curvature_round_of_a_notch_s_edge_ends_on_the_cylinder() {
    const R: f64 = 9.5;
    let w = equal_area_thumbweight();
    let segment = R * R * fmath::acos(5.0 / R) - 5.0 * (R * R - 25.0).sqrt();
    for r in [0.9, 1.0, 1.5, 2.5] {
        let want = PI * R * R * 30.0 - 4.0 * segment
            + under_gn_section(r, w, 20_000, |x| {
                2.0 * (R * R - (5.0 + x) * (5.0 + x)).sqrt()
            });
        let mut got = [0.0; 2];
        for (i, foot) in [false, true].into_iter().enumerate() {
            let case = format!("notch at foot {foot}, r {r}");
            let z = if foot { -2.0 } else { 26.0 };
            let edge = [5.0, 0.0, if foot { 4.0 } else { 26.0 }];
            got[i] = notch_round(&case, R, 30.0, [5.0, -10.0, z], [8.0, 20.0, 6.0], edge, r);
            assert!(
                (got[i] - want).abs() <= 1e-8 * want,
                "{case}: {} vs {want}",
                got[i]
            );
        }
        assert!((got[0] - got[1]).abs() <= 1e-8 * want, "r {r}: {got:?}");
    }
}

/// The same on a cylinder R 20 x 40 with a 10 x 10 notch at its head, at r 1, 1.5 and 2.5.
#[test]
fn a_curvature_round_of_a_wider_cylinder_s_notch_closes() {
    const R: f64 = 20.0;
    let w = equal_area_thumbweight();
    let segment = R * R * fmath::acos(10.0 / R) - 10.0 * (R * R - 100.0).sqrt();
    for r in [1.0, 1.5, 2.5] {
        let case = format!("R 20 notch, r {r}");
        let want = PI * R * R * 40.0 - 10.0 * segment
            + under_gn_section(r, w, 20_000, |x| {
                2.0 * (R * R - (10.0 + x) * (10.0 + x)).sqrt()
            });
        let got = notch_round(
            &case,
            R,
            40.0,
            [10.0, -25.0, 30.0],
            [15.0, 50.0, 20.0],
            [10.0, 0.0, 30.0],
            r,
        );
        assert!((got - want).abs() <= 1e-8 * want, "{case}: {got} vs {want}");
    }
}

// ------------------------------------------------------------------- #25498

/// A web [0, 20] x [0, 60] x [-100, 0] with a cheek 16 thick on its face y = 0, from the
/// web's side x = 0 (or x = 20, `mirror_x`): the profile (y, z) = (0, 0), (-80, -60),
/// (-80, -100), (0, -100), so the cheek's sloped face meets the web's top at the web's front
/// edge, for 16 of its 20.
fn sloped_step_part(mirror_x: bool) -> Brep {
    step_part(mirror_x, -60.0)
}

/// The sloped step part with the cheek's slope through (y, z) = (-80, `rise`): falling
/// (`rise` < 0) the web's top edge over it is convex, rising it is concave.
fn step_part(mirror_x: bool, rise: f64) -> Brep {
    let web = block([0.0, 0.0, -100.0], [20.0, 60.0, 100.0]);
    let doc = Document::default();
    // the frame's x is y and its y is z (z along +x), or -z (z along -x)
    let (x0, z, flip) = if mirror_x {
        (20.0, [-1.0, 0.0, 0.0], -1.0)
    } else {
        (0.0, [1.0, 0.0, 0.0], 1.0)
    };
    let pts = [[0.0, 0.0], [-80.0, rise], [-80.0, -100.0], [0.0, -100.0]]
        .map(|[y, zz]| Point2::new(y, flip * zz));
    let segs: Vec<Segment> = (0..4)
        .map(|i| Segment::line(pts[i], pts[(i + 1) % 4]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let cheek = extrude(
        &region,
        &frame([x0, 0.0, 0.0], z, [0.0, 1.0, 0.0]),
        Span::new(mm(0.0), mm(16.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    op(&web, &cheek, BooleanOp::Union)
}

/// #25498 (#25410): the web's top edge over the cheek's slope, rounded alone, ends smoothly
/// across the step where the cheek's slope gives way to the web's front: it builds valid,
/// with less volume, either way round.
#[test]
fn a_smooth_end_across_a_sloped_step_builds() {
    for mirror_x in [false, true] {
        let part = sloped_step_part(mirror_x);
        let before = vol(&part);
        let x_mid = if mirror_x { 12.0 } else { 8.0 };
        let e1 = edge_at(&part, [x_mid, 0.0, 0.0]);
        for r in [5.0, 15.0] {
            let case = format!("mirror_x {mirror_x} r {r}");
            let made = round(&part, vec![e1], r).unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &made);
            // the pin's counts: faces, edges, vertices
            let counts = [
                made.faces().len(),
                made.edges().len(),
                made.vertices().len(),
            ];
            assert_eq!(counts, [11, 26, 17], "{case}");
            let taken = before - vol(&made);
            // both volumes are asked to 1e-12 of the part's
            let off = (taken - step_spandrel(r)).abs();
            assert!(off <= 2e-12 * before, "{case}: {taken}");
            // row PF2525: the round's cap and the cheek's side share the plane through the
            // step corner; the cap ends at the web's front (y >= 0) and the side at the
            // round's section (y <= 0), so the two never cover one sheet twice
            let x_end = if mirror_x { 4.0 } else { 16.0 };
            let mut on_end: Vec<[f64; 2]> = Vec::new();
            for f in made.faces() {
                let ys: Vec<Point3> = f
                    .uses()
                    .flat_map(|u| {
                        let [a, b] = made.edge(u.record().edge).unwrap().ends();
                        [a, b].map(|v| made.vertex(v).unwrap().point())
                    })
                    .collect();
                if ys.iter().all(|p| (p.x - x_end).abs() <= 1e-9) {
                    let lo = ys.iter().map(|p| p.y).fold(f64::INFINITY, f64::min);
                    let hi = ys.iter().map(|p| p.y).fold(f64::NEG_INFINITY, f64::max);
                    on_end.push([lo, hi]);
                }
            }
            on_end.sort_by(|a, b| a[0].total_cmp(&b[0]));
            let [side, cap] = on_end.as_slice() else {
                panic!("{case}: {on_end:?}");
            };
            assert!(side[1] <= 1e-9 && cap[0] >= -1e-9, "{case}: {on_end:?}");
            let full = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
            assert!(full.is_clean(), "{case}: {full:?}");
        }
    }
}

/// The round's section between the web's top and the cheek's slope, which turn by
/// `atan(60 / 80)`, run along the cheek's 16: `16 r^2 (tan(t / 2) - t / 2)`. The pin's volumes
/// (303f928276) are this, both ways round and for both slopes.
fn step_spandrel(r: f64) -> f64 {
    let t = fmath::atan2(60.0, 80.0);
    16.0 * r * r * (fmath::tan(t / 2.0) - t / 2.0)
}

/// Row PF1300: the concave twin of the sloped step (the cheek's slope rising), its edge over
/// the slope rounded alone. At the step corner (16, 0, 0) the web's top runs straight on
/// past the edge, and the round ends on the cheek's side x = 16, the squarer of its two end
/// faces, as the pin caps it there: its rail on the web's top stops at x = 16 and does not
/// run on to the web's far side, and it adds exactly the section along the 16.
#[test]
fn a_concave_end_across_a_rising_step_is_capped_on_the_cheek_s_side() {
    for mirror_x in [false, true] {
        let part = step_part(mirror_x, 60.0);
        let before = vol(&part);
        let x_mid = if mirror_x { 12.0 } else { 8.0 };
        let e1 = edge_at(&part, [x_mid, 0.0, 0.0]);
        for r in [3.0, 5.0, 15.0] {
            let case = format!("mirror_x {mirror_x} r {r}");
            let made = round(&part, vec![e1], r).unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &made);
            assert_eq!(made.faces().len(), 10, "{case}");
            let added = vol(&made) - before;
            // both volumes are asked to 1e-12 of the part's
            let off = (added - step_spandrel(r)).abs();
            assert!(off <= 2e-12 * before, "{case}: {added}");
        }
    }
}

/// Two adjacent rounds on either side of the step corner (16, 0, 0), where four edges meet,
/// are refused by name at that corner, not built open.
#[test]
fn adjacent_rounds_at_a_four_edge_step_corner_are_refused_at_it() {
    let part = sloped_step_part(false);
    let e1 = edge_at(&part, [8.0, 0.0, 0.0]);
    let e2 = edge_at(&part, [18.0, 0.0, 0.0]);
    for r in [3.0, 5.0, 15.0] {
        let got = round(&part, vec![e1, e2], r);
        let err = got.expect_err(&format!("r {r}: built"));
        let vertex = match &err {
            InsertError::Corner { vertex, .. }
            | InsertError::Crowded { vertex }
            | InsertError::ViaSetback { vertex, .. } => *vertex,
            other => panic!("r {r}: {other:?}"),
        };
        let at = part.vertex(vertex).unwrap().point();
        assert!(
            (at - Point3::new(16.0, 0.0, 0.0)).length() < 1e-6,
            "r {r}: at {at:?}"
        );
    }
}

// ------------------------------------------------------------------- #25385

/// The stair twin: the slab [0, 10] x [-10, 10] x [-10, 0] with the riser [0, 10]^3 on its
/// back half, the riser's side x = 0 imprinted with the box [-5, 0] x [0, 10] x [0, 10] so
/// that the two share one wall x = 0 split along the seam from V = 0 to (0, 10, 0).
fn stair_twin_of_four_edges() -> Brep {
    let twin = op(
        &block([0.0, -10.0, -10.0], [10.0, 20.0, 10.0]),
        &block([0.0; 3], [10.0, 10.0, 10.0]),
        BooleanOp::Union,
    );
    let tool = block([-5.0, 0.0, 0.0], [5.0, 10.0, 10.0]);
    with_cx(|cx| imprint(&twin, &tool, Imprint::EdgesAndFaces, cx))
        .unwrap()
        .body
}

/// The roll-over's material: `int_0^(pi/2) rho r2^2 (1 - sin phi) sin phi asin(r1 / rho)`
/// with `rho = r1 + r2 - r2 cos phi` (the pin's `roll_over_material`).
fn roll_over_material(r1: f64, r2: f64) -> f64 {
    let f = |phi: f64| {
        let rho = r1 + r2 - r2 * fmath::cos(phi);
        rho * r2 * r2 * (1.0 - fmath::sin(phi)) * fmath::sin(phi) * fmath::asin((r1 / rho).min(1.0))
    };
    simpson(f, 0.0, PI / 2.0, 20_000)
}

/// The twin rounded r1 on E1 and r2 on E2 as the Roll-over.
fn rolled_volume(r1: f64, r2: f64) -> f64 {
    let strip = 1.0 - PI / 4.0;
    3000.0 - 10.0 * strip * r1 * r1 + (10.0 - r1) * strip * r2 * r2 + roll_over_material(r1, r2)
}

/// The twin's E1 at 1 and E2 at 0.4 in one call roll over (the pin's
/// `a_ledge_twin_of_four_edges_rolls_over_in_one_call`, the base of #25385's case).
#[test]
fn a_ledge_twin_of_four_edges_rolls_over_in_one_call() {
    let (r1, r2) = (1.0, 0.4);
    let b = stair_twin_of_four_edges();
    let e1 = edge_at(&b, [0.0, -5.0, 0.0]);
    let e2 = edge_at(&b, [5.0, 0.0, 0.0]);
    let made = run(
        &b,
        &[
            ask(vec![e1], r1, Section::Circle),
            ask(vec![e2], r2, Section::Circle),
        ],
    )
    .unwrap();
    sound("rolled", &made);
    let want = rolled_volume(r1, r2);
    assert!(rel(vol(&made), want) < 1e-11, "{} {want}", vol(&made));
}

/// The same Roll-over with per-edge turn rules (#25510): the first pass takes the convex
/// edge's rule, the second each remnant of the concave edge its own (the pin's
/// `remnant_turns`), the run-on arc the blend's turn. The roll-over turns no corner of two
/// rounds, so the twin is the closed form whichever rules and groups the edges carry.
#[test]
fn a_ledge_twin_rolls_over_with_its_edges_turn_rules() {
    use scx_blend::{BlendOptions, EdgeTurn, TurnChoice, blend_with};
    let (r1, r2) = (1.0, 0.4);
    let b = stair_twin_of_four_edges();
    let e1 = edge_at(&b, [0.0, -5.0, 0.0]);
    let e2 = edge_at(&b, [5.0, 0.0, 0.0]);
    let want = rolled_volume(r1, r2);
    for (t1, t2) in [
        (TurnChoice::Mitre, TurnChoice::Auto),
        (TurnChoice::Auto, TurnChoice::Mitre),
    ] {
        for (g1, g2) in [(0, 1), (1, 0)] {
            let case = format!("{t1:?} {g1}, {t2:?} {g2}");
            let opts = BlendOptions {
                edge_turns: vec![EdgeTurn::new(e1, t1, g1), EdgeTurn::new(e2, t2, g2)],
                ..BlendOptions::default()
            };
            let made = with_cx(|cx| {
                blend_with(
                    &b,
                    &[
                        ask(vec![e1], r1, Section::Circle),
                        ask(vec![e2], r2, Section::Circle),
                    ],
                    &opts,
                    cx,
                )
            })
            .unwrap_or_else(|e| panic!("{case}: {e:?}"))
            .done
            .body;
            sound(&case, &made);
            assert!(
                rel(vol(&made), want) < 1e-11,
                "{case}: {} {want}",
                vol(&made)
            );
        }
    }
}

/// The twin rounded 1 and 1. Its split ends at V, where the cliff's rim does too, so it stays
/// there. The pin refuses this one (`a_ledge_twin_whose_roll_over_does_not_build_keeps_its_refusal`),
/// and so does scx, as the pin does: a convex and a concave round at a vertex of four edges
/// that is not the Mixed corner (`MixedOfFourEdges`, row `PF2332`; before it, the convex
/// round's end was refused as no smooth vertex's end, row `PF982`). Main ended it flat at
/// y = -1 (row `PF951`).
#[test]
fn a_ledge_twin_of_two_equal_rounds_is_refused_as_the_pin() {
    let b = stair_twin_of_four_edges();
    let e1 = edge_at(&b, [0.0, -5.0, 0.0]);
    let e2 = edge_at(&b, [5.0, 0.0, 0.0]);
    let got = round(&b, vec![e1, e2], 1.0).map(|b| vol(&b));
    assert!(refused_as_four_edges(&got), "{got:?}");
}

/// Refused at a round's end, as the pin's `continuing_edges` leaves it (row `PF982`).
/// The pin's `MIXED_CORNER_OF_FOUR_EDGES` (#10876), refused after the Roll-over is tried
/// (row `PF2332`).
fn refused_as_four_edges<T>(got: &Result<T, InsertError>) -> bool {
    matches!(got, Err(InsertError::MixedOfFourEdges { .. }))
}

/// #25385: the twin with its slab's bottom z = -10 split on its own plane along the diagonal
/// from (10, -10, -10) to (0, 10, -10), and in the same call the three edges at the far bottom
/// corner C = (10, -10, -10) rounded 1/2, where only that split meets them. C's rounds are
/// clear of V's: the volume is the rolled closed form less C's corner, three edge strips
/// (1 - pi/4) rho^2 over their lengths past the corner's cube (20, 10 and 10, less rho each)
/// and that cube less the ball's eighth, rho^3 (1 - pi/6).
#[test]
fn a_ledge_twin_rolls_over_where_a_corner_of_three_picks_loses_its_split() {
    let (r1, r2, rho) = (1.0, 0.4, 0.5);
    let twin = stair_twin_of_four_edges();
    let bottom = twin
        .faces()
        .find(|f| match f.surface() {
            scx_surface::Surface::Plane(pl) => {
                let z = pl.frame().z().as_vec();
                z.z.abs() > 1.0 - 1e-12 && (pl.frame().origin().z + 10.0).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id();
    let n = 5f64.sqrt();
    let diagonal = scx_surface::Surface::Plane(scx_surface::Plane::new(frame(
        [10.0, -10.0, -10.0],
        [2.0 / n, 1.0 / n, 0.0],
        [0.0, 0.0, 1.0],
    )));
    let b = with_cx(|cx| {
        split_faces(
            &twin,
            &[bottom],
            &[scx_boolean::Tool::Surface(&diagonal)],
            cx,
        )
    })
    .unwrap()
    .body;
    assert_eq!(b.faces().len(), twin.faces().len() + 1);
    let asks = [
        ask(vec![edge_at(&b, [0.0, -5.0, 0.0])], r1, Section::Circle),
        ask(vec![edge_at(&b, [5.0, 0.0, 0.0])], r2, Section::Circle),
        ask(
            vec![
                edge_at(&b, [10.0, 0.0, -10.0]),
                edge_at(&b, [5.0, -10.0, -10.0]),
                edge_at(&b, [10.0, -10.0, -5.0]),
            ],
            rho,
            Section::Circle,
        ),
    ];
    let made = run(&b, &asks).unwrap();
    sound("rolled and C", &made);
    let corner =
        rho * rho * rho * (1.0 - PI / 6.0) + (1.0 - PI / 4.0) * rho * rho * (40.0 - 3.0 * rho);
    let want = rolled_volume(r1, r2) - corner;
    assert!(rel(vol(&made), want) < 1e-11, "{} {want}", vol(&made));
}

// ------------------------------------------------------------------- #25520

/// A stair of a top z = 10 for x in [0, 10], a riser x = 10 down to z = 5 and a tread z = 5
/// to x = 20, 10 deep along y, shifted by `d` along each axis.
fn stair(d: f64) -> Brep {
    let lo = block([d, d, d], [20.0, 10.0, 5.0]);
    op(
        &lo,
        &block([d, d, d + 5.0], [10.0, 10.0, 5.0]),
        BooleanOp::Union,
    )
}

/// #25520: the convex round on the stair's top edge and the concave one at its foot, both r,
/// leave rails on the riser 5 - 2 r apart, 1.5 r at r = 10/7: each band lies beside the other's
/// rail and is proved clear, so both build, with the closed-form volume (the convex strip
/// takes (1 - pi/4) r^2, the concave adds it, over 10 each). The same a million away builds
/// the same.
#[test]
fn a_band_beside_another_rail_at_one_and_a_half_widths_is_clear() {
    let r = 10.0 / 7.0;
    let mut got = Vec::new();
    for d in [0.0, 1e6] {
        let b = stair(d);
        let top = edge_at(&b, [d + 10.0, d + 5.0, d + 10.0]);
        let foot = edge_at(&b, [d + 10.0, d + 5.0, d + 5.0]);
        let made = round(&b, vec![top, foot], r).unwrap_or_else(|e| panic!("shift {d}: {e:?}"));
        sound(&format!("shift {d}"), &made);
        got.push(vol(&made));
    }
    let want = 1500.0;
    assert!(rel(got[0], want) < 1e-12, "{} {want}", got[0]);
    assert!(rel(got[1], want) < 1e-9, "{} {want}", got[1]);
}

// ------------------------------------------------------------------- #10876, #16286

/// The stair twin as it is joined: its slab's and riser's walls one face, three edges at V.
fn stair_twin() -> Brep {
    op(
        &block([0.0, -10.0, -10.0], [10.0, 20.0, 10.0]),
        &block([0.0; 3], [10.0, 10.0, 10.0]),
        BooleanOp::Union,
    )
}

/// The middle of the convex round's end arc, r 1, on the riser's front.
fn arc_middle() -> [f64; 3] {
    let s = core::f64::consts::FRAC_1_SQRT_2;
    [1.0 - s, 0.0, -1.0 + s]
}

/// The tori of `b`, as their radii and their number of edges.
fn tori(b: &Brep) -> Vec<(f64, f64, usize)> {
    b.faces()
        .filter_map(|f| match f.surface() {
            scx_surface::Surface::Torus(t) => Some((
                t.major().mm(),
                t.minor().mm(),
                f.loops().map(|l| l.uses().count()).sum(),
            )),
            _ => None,
        })
        .collect()
}

/// The pin's `a_stair_rounded_convex_first_rolls_its_concave_chain_over_the_round`: the
/// convex round as its own feature, then what is left of the concave edge with its end arc.
/// One torus, of radii 2 and 1 and four edges.
#[test]
fn a_stair_rounded_convex_first_rolls_its_concave_chain_over_the_round() {
    let b = stair_twin();
    let first = round(&b, vec![edge_at(&b, [0.0, -5.0, 0.0])], 1.0).unwrap();
    let chain = vec![
        edge_at(&first, [5.0, 0.0, 0.0]),
        edge_at(&first, arc_middle()),
    ];
    let made = round(&first, chain, 1.0).unwrap();
    sound("rolled", &made);
    let want = rolled_volume(1.0, 1.0);
    assert!(rel(vol(&made), want) < 1e-11, "{} {want}", vol(&made));
    assert_eq!(tori(&made), vec![(2.0, 1.0, 4)]);
}

/// The pin's `a_ledge_twin_whose_roll_over_does_not_build_keeps_its_refusal`: both edges of the
/// four-edge twin at 1, or one at 0.9. The pin refuses the corner of four edges, and so does scx
/// (`MixedOfFourEdges`, row `PF2332`; main ended the convex round on the concave one, row
/// `PF951`).
#[test]
fn a_ledge_twin_whose_roll_over_does_not_build_keeps_its_refusal() {
    let b = stair_twin_of_four_edges();
    for (r1, r2) in [(1.0, 1.0), (1.0, 0.9), (0.9, 1.0)] {
        let got = run(
            &b,
            &[
                ask(vec![edge_at(&b, [0.0, -5.0, 0.0])], r1, Section::Circle),
                ask(vec![edge_at(&b, [5.0, 0.0, 0.0])], r2, Section::Circle),
            ],
        )
        .map(|b| vol(&b));
        assert!(refused_as_four_edges(&got), "{r1} {r2}: {got:?}");
    }
}

/// The pin's `a_stair_whose_riser_overhangs_the_wall_still_refuses_its_corner`: the riser runs
/// out past the slab's wall, so the edge between them is concave and no ledge's seam. The
/// vertex has four edges, a convex and a concave round meeting there, and the pin refuses it
/// up front (`MIXED_CORNER_OF_FOUR_EDGES`, #10876); so does scx, before either pass (row
/// `PF2332`; before it scx refused only at the convex round's end cap).
#[test]
fn a_stair_whose_riser_overhangs_the_wall_still_refuses_its_corner() {
    let b = op(
        &block([0.0, -10.0, -10.0], [10.0, 20.0, 10.0]),
        &block([-5.0, 0.0, 0.0], [15.0, 10.0, 10.0]),
        BooleanOp::Union,
    );
    let (convex, concave) = (edge_at(&b, [0.0, -5.0, 0.0]), edge_at(&b, [5.0, 0.0, 0.0]));
    let got = round(&b, vec![convex, concave], 1.0).map(|b| vol(&b));
    assert!(
        matches!(
            got,
            Err(InsertError::MixedOfFourEdges { edges, rolled: None, .. })
                if edges == [convex, concave]
        ),
        "{got:?}"
    );
    // each alone builds, as in the pin (3497.854 and 3502.146): the slab's edge 10 long,
    // the riser's 10, each strip (1 - pi/4) r^2 over its length
    let strip = 10.0 * (1.0 - PI / 4.0);
    for (e, want) in [(convex, 3500.0 - strip), (concave, 3500.0 + strip)] {
        let one = round(&b, vec![e], 1.0).unwrap();
        sound("alone", &one);
        assert!(rel(vol(&one), want) < 1e-9, "{} {want}", vol(&one));
    }
}

/// The pin's `an_oversized_ledge_chain_keeps_its_refusal`: the chain at 12, past the riser's
/// height and the slab's length.
#[test]
fn an_oversized_ledge_chain_keeps_its_refusal() {
    let b = stair_twin();
    let first = round(&b, vec![edge_at(&b, [0.0, -5.0, 0.0])], 1.0).unwrap();
    let chain = vec![
        edge_at(&first, [5.0, 0.0, 0.0]),
        edge_at(&first, arc_middle()),
    ];
    let got = round(&first, chain, 12.0).map(|b| vol(&b));
    assert!(
        matches!(
            got,
            Err(InsertError::Unrolled {
                why: scx_blend::RollWhy::Concave,
                ..
            })
        ),
        "{got:?}"
    );
}

/// The pin's `a_ledge_chain_whose_arc_overflows_away_from_the_cliff_keeps_its_refusal`: the
/// riser notched beside the wall at 0.9, so the arc's rail leaves its front over the notch's
/// edges, away from the cliff's rim.
#[test]
fn a_ledge_chain_whose_arc_overflows_away_from_the_cliff_keeps_its_refusal() {
    let b = op(
        &stair_twin(),
        &block([0.0, 0.0, 0.9], [0.95, 10.0, 9.1]),
        BooleanOp::Subtract,
    );
    let first = round(&b, vec![edge_at(&b, [0.0, -5.0, 0.0])], 1.0).unwrap();
    let chain = vec![
        edge_at(&first, [5.0, 0.0, 0.0]),
        edge_at(&first, arc_middle()),
    ];
    let got = round(&first, chain, 1.0).map(|b| vol(&b));
    assert!(
        matches!(
            got,
            Err(InsertError::Unrolled {
                why: scx_blend::RollWhy::Concave,
                ..
            })
        ),
        "{got:?}"
    );
}

/// The pin's `a_pocket_floor_with_rounded_corners_is_rounded_as_before`: a loop of concave
/// lines and arcs, each G1 into the next, is no ledge's chain.
#[test]
fn a_pocket_floor_with_rounded_corners_is_rounded_as_before() {
    const RC: f64 = 8.0;
    let b = op(
        &block([0.0; 3], [30.0, 30.0, 10.0]),
        &block([5.0, 5.0, 4.0], [20.0, 20.0, 10.0]),
        BooleanOp::Subtract,
    );
    let upright = [[5.0, 5.0], [25.0, 5.0], [25.0, 25.0], [5.0, 25.0]]
        .map(|[x, y]| edge_at(&b, [x, y, 7.0]))
        .to_vec();
    let b = round(&b, upright, RC).unwrap();
    let c = RC * (1.0 - core::f64::consts::FRAC_1_SQRT_2);
    let (lo, hi) = (5.0 + c, 25.0 - c);
    let floor = [
        [15.0, 5.0],
        [25.0, 15.0],
        [15.0, 25.0],
        [5.0, 15.0],
        [lo, lo],
        [hi, lo],
        [hi, hi],
        [lo, hi],
    ]
    .map(|[x, y]| edge_at(&b, [x, y, 4.0]))
    .to_vec();
    let made = round(&b, floor.clone(), 1.0).unwrap();
    sound("pocket", &made);
    let strip = 1.0 - PI / 4.0;
    let centroid = (5.0 / 6.0 - PI / 4.0) / strip;
    let want = 9000.0 - 2400.0
        + 4.0 * strip * RC * RC * 6.0
        + 4.0 * strip * (20.0 - 2.0 * RC)
        + 4.0 * strip * (PI / 2.0) * (RC - centroid);
    assert!(rel(vol(&made), want) < 1e-11, "{} {want}", vol(&made));
    // past the walls' height 6 it is refused
    let got = round(&b, floor, 7.0).map(|b| vol(&b));
    assert!(
        matches!(
            got,
            Err(InsertError::Unrolled {
                why: scx_blend::RollWhy::Concave,
                ..
            })
        ),
        "{got:?}"
    );
}

/// PF1104: the stair's 3x2 corner (both rounds asked in one call) is the pin's three-sided
/// patch: the pin's ribs (the concave one through the pin's stations exactly), its point
/// side at fv0 = (0, 0, 1), within the pin's volume (3000.001720614087) to 2e-3. As the
/// pin's WR-547 (PF1119) the patch is refined and its side rows projected into the sides'
/// tangent planes until every side reads within the seam check's 0.5 degrees (32 spans
/// here): read at 65 stations the seams turn by under 0.1 degrees (the bare patch: 15, 11
/// and 35).
#[test]
fn the_stair_3x2_corner_is_the_pin_s_three_sided_patch() {
    use scx_nurbs::Approach;
    let b = stair_twin();
    let edges = vec![edge_at(&b, [0.0, -5.0, 0.0]), edge_at(&b, [5.0, 0.0, 0.0])];
    let made = round(&b, edges, 1.0).unwrap();
    assert_eq!(class(&made), Class::Solid);
    assert_eq!(
        (
            made.faces().count(),
            made.edges().count(),
            made.vertices().count()
        ),
        (11, 26, 16)
    );
    let v = vol(&made);
    assert!((v - 3000.001720614087).abs() < 2e-3, "{v}");
    let patches: Vec<_> = made
        .faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Nurbs(_)))
        .collect();
    let [patch] = patches.as_slice() else {
        panic!("{} patches", patches.len());
    };
    let s = patch.surface();
    let ap = |x: f64| {
        if x >= 1.0 {
            Approach::Below
        } else {
            Approach::Above
        }
    };
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let mut worst = [0.0_f64; 3];
    for i in 0..=64 {
        let t = f64::from(i) / 64.0;
        // the concave rib (u = 0) from fv1 to fv0: the section arc's rational quadratic,
        // its middle control (0.5, 0, 0) at weight 1/sqrt 2
        let bz = [(1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t) * h, t * t];
        let den = bz[0] + bz[1] + bz[2];
        let want = Point3::new((bz[0] + 0.5 * bz[1]) / den, -bz[0] / den, bz[2] / den);
        let got = s.point(Point2::new(0.0, t));
        assert!(got.distance(want) < 1e-9, "t {t}: {got:?} {want:?}");
        for (side, slot) in worst.iter_mut().enumerate() {
            let uv = match side {
                0 => [t, 0.0],
                1 => [0.0, t],
                _ => [1.0, t],
            };
            let p = s.point(Point2::new(uv[0], uv[1]));
            let want = match side {
                0 => Vec3::new(p.x - 1.0, 0.0, p.z + 1.0),
                1 => Vec3::new(0.0, p.y + 1.0, p.z - 1.0),
                _ => Vec3::new(1.0, 0.0, 0.0),
            };
            // fv0 is the point side: no normal there
            if let Some(n) = s.normal(Point2::new(uv[0], uv[1]), [ap(uv[0]), ap(uv[1])]) {
                let n = n.as_vec();
                let a = fmath::atan2(n.cross(want).length(), n.dot(want)).to_degrees();
                *slot = slot.max(a.min(180.0 - a));
            }
        }
    }
    // convex seam, concave seam, wall line (degrees)
    assert!(
        worst[0] < 0.1 && worst[1] < 0.07 && worst[2] < 0.12,
        "{worst:?}"
    );
}
