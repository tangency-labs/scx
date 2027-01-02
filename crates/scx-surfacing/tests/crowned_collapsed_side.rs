// Written for solidcorex. Apache-2.0.
//! A crown on a boundary surface with a side collapsed to a point, the way SolidCraft makes one
//! over three sketch lines (issue #4943): `scx_surfacing::bridge::boundary_surface` with a point
//! for the fourth side, then `scx_repair::crown_sheet`.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, EdgeUse, UseGeom};
use scx_make::{EndOrder, PatchSide};
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_repair::{Continuity, Fill, PatchCause, RepairCause, RepairError, crown_sheet};
use scx_surfacing::bridge::{BoundaryCurve, CurveSource, boundary_surface};

const EQUILATERAL: [[f64; 2]; 3] = [[0.0, 0.0], [20.0, 0.0], [10.0, 17.320_508_075_688_77]];

fn g0(source: CurveSource) -> BoundaryCurve {
    BoundaryCurve {
        source,
        order: EndOrder::G0,
        strength: None,
    }
}

fn line(a: Point3, b: Point3) -> PatchSide {
    let l = scx_curve::Line::new(a, b - a).unwrap();
    PatchSide::new(scx_curve::Curve::Line(l), Extent1d::new(0.0, 1.0).unwrap())
}

/// A circle on z = 0, read from its `up` Y.
fn circle(centre: Point3, up: f64, radius: f64) -> scx_curve::Curve {
    let frame = scx_num::frame::Frame::new(centre, Vec3::Z * up, Vec3::Y * up).unwrap();
    let r = scx_num::units::Length::from_mm(radius);
    scx_curve::Curve::Circle(
        scx_curve::Circle::new(frame, r, scx_num::frame::Sense::Forward).unwrap(),
    )
}

/// The flat sheet over a triangle's three lines on z = 0, the line from `start` opposite the
/// collapsed side, drawn the other way round where `back`. `place` is which of the four sides
/// collapses: the first or the second across, the first or the second along.
fn sheet(corners: [[f64; 2]; 3], start: usize, back: bool, place: usize) -> Brep {
    let p = |k: usize| {
        let [x, y] = corners[(if back { start + 6 - k } else { start + k }) % 3];
        Point3::new(x, y, 0.0)
    };
    let side = |k: usize| g0(CurveSource::Side(line(p(k), p(k + 1))));
    let mut ends = [side(0), g0(CurveSource::Point(p(2)))];
    if place.is_multiple_of(2) {
        ends.reverse();
    }
    let beside = [side(1), side(2)];
    let (us, vs) = if place < 2 {
        (ends, beside)
    } else {
        (beside, ends)
    };
    boundary_surface(&us, &vs, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn crown(
    sheet: &Brep,
    crown: f64,
    contact: Continuity,
    proofs: Proofs,
) -> Result<Brep, RepairError> {
    let (d, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let made = crown_sheet(sheet, crown, contact, &mut cx)?;
    assert_eq!(made.holes[0].fill, Fill::Dome);
    let body = made.done.body;
    let class = scx_check::check(&body, &mut cx, scx_check::Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, scx_check::Class::Sheet);
    Ok(body)
}

fn curves(b: &Brep) -> Vec<EdgeShape> {
    b.edges()
        .map(|e| e.shape().clone())
        .filter(|s| matches!(s, EdgeShape::Curve { .. }))
        .collect()
}

/// The height of a dome at a place of the plane z = 0, whose coordinates its parameters are but
/// for a turn and a shift.
fn height(dome: &Brep, q: [f64; 2]) -> f64 {
    let s = dome.faces().next().unwrap().surface().clone();
    let scx_surface::Surface::Nurbs(net) = &s else {
        unreachable!("a dome is a net")
    };
    let [u, v] = [
        scx_nurbs_surface::ParamAxis::U,
        scx_nurbs_surface::ParamAxis::V,
    ]
    .map(|a| net.knot_vector(a).domain().mid());
    let j = s.jet::<1>(Point2::new(u, v), [Approach::Above; 2]);
    let (o, a, b) = (
        s.point(Point2::new(u, v)),
        j.get(1, 0).unwrap(),
        j.get(0, 1).unwrap(),
    );
    let (x, y, det) = (q[0] - o.x, q[1] - o.y, a.x * b.y - a.y * b.x);
    let at = s.point(Point2::new(
        u + (x * b.y - y * b.x) / det,
        v + (a.x * y - a.y * x) / det,
    ));
    assert!((at.x - q[0]).abs() + (at.y - q[1]).abs() < 1e-9);
    at.z
}

/// The volume between a dome over the triangle and its plane: `n * n` small triangles, each
/// read at the middles of its sides.
fn volume(dome: &Brep, [a, b, c]: [[f64; 2]; 3], n: u32) -> f64 {
    let h = 1.0 / f64::from(n);
    let at = |i: f64, j: f64| {
        height(
            dome,
            [0, 1].map(|d| a[d] + (b[d] - a[d]) * i * h + (c[d] - a[d]) * j * h),
        )
    };
    let mut sum = 0.0;
    for i in 0..n {
        for j in 0..n - i {
            let (x, y) = (f64::from(i), f64::from(j));
            sum += at(x + 0.5, y) + at(x, y + 0.5) + at(x + 0.5, y + 0.5);
            if i + j + 1 < n {
                sum += at(x + 0.5, y + 1.0) + at(x + 1.0, y + 0.5) + at(x + 0.5, y + 0.5);
            }
        }
    }
    sum * area([a, b, c]) * h * h / 3.0
}

fn area([a, b, c]: [[f64; 2]; 3]) -> f64 {
    0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])).abs()
}

/// The z of the face's normal a little way in from the middle of its domain.
fn up(b: &Brep) -> f64 {
    let f = b.faces().next().unwrap();
    let scx_surface::Surface::Nurbs(net) = f.surface() else {
        unreachable!("a net")
    };
    let [u, v] = [
        scx_nurbs_surface::ParamAxis::U,
        scx_nurbs_surface::ParamAxis::V,
    ]
    .map(|a| net.knot_vector(a).domain().mid());
    let j = f
        .surface()
        .jet::<1>(Point2::new(u, v), [Approach::Above; 2]);
    j.get(1, 0).unwrap().cross(j.get(0, 1).unwrap()).z.signum()
}

/// Over an equilateral triangle the dome is known by hand. With `l` the distances to the three
/// sides in parts of the triangle's height, `lap(l0 l1 l2)` is constant, so the dome held tangent
/// is `H (27 l0 l1 l2)^2`. `H` is the crown times 1.02 times the diagonal of the 20 by 17.32 box,
/// `10 sqrt 7`, at the middle; the volume is `729 * 2 A * (2! 2! 2!) / 8! = 0.2892857 A` times `H`.
/// So from each line, both ways round, whichever of the four sides is the point. The dome's area
/// is that closed form's, integrated numerically.
#[test]
fn a_crown_over_three_lines_has_its_height_and_volume_by_hand() {
    let middle = [10.0, 17.320_508_075_688_77 / 3.0];
    let mut wrong = Vec::new();
    for (share, skin) in [(0.1, 188.235_902), (0.5, 384.293_282)] {
        let high = share * 10.2 * 7.0_f64.sqrt();
        let held = high * area(EQUILATERAL) * 729.0 * 16.0 / 40_320.0;
        for (start, back) in (0..3).flat_map(|k| [(k, false), (k, true)]) {
            // All four sides at the higher crown, one each at the lower.
            let places = if share > 0.2 { 0..4 } else { start..start + 1 };
            for place in places {
                let flat = sheet(EQUILATERAL, start, back, place);
                assert_eq!((flat.edges().len(), curves(&flat).len()), (4, 3));
                let proofs = if place.is_multiple_of(2) {
                    Proofs::Prove
                } else {
                    Proofs::Sample
                };
                let b = crown(&flat, share, Continuity::G1, proofs).unwrap();
                // The sheet's own three lines and corners, nothing left of the point's side.
                assert_eq!((b.edges().len(), b.vertices().len()), (3, 3));
                assert_eq!(curves(&b), curves(&flat));
                assert!(up(&b) * up(&flat) > 0.0, "turned over");
                let (h, v) = (height(&b, middle), volume(&b, EQUILATERAL, 24));
                let a = scx_mass::area(
                    &b,
                    scx_mass::RelAccuracy::new(1e-7).unwrap(),
                    &mut Scratch::new(),
                    &mut scx_num::budget::Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .value;
                let off = [h / high, v / held, a / skin].map(|x| (x - 1.0).abs());
                if off.iter().any(|x| *x > 5e-4) {
                    wrong.push(format!(
                        "{share} from {start}, back {back}, side {place}: {h} {v} {a}"
                    ));
                }
            }
        }
        assert!(wrong.is_empty(), "{high} {held}: {wrong:#?}");
    }
}

/// The same triangle as a planar face gives the same dome as the network's sheet, for a triangle
/// with two equal sides, one with three different ones and one with an obtuse angle, held tangent
/// and held with its curvature, upwards and downwards.
#[test]
fn a_crown_over_three_lines_is_the_planar_sheets() {
    let triangles = [
        ([[0.0, 0.0], [20.0, 0.0], [10.0, 15.0]], 0.5, Continuity::G1),
        (
            [[0.0, 0.0], [30.0, 0.0], [11.0, 24.0]],
            -0.5,
            Continuity::G2,
        ),
        ([[0.0, 0.0], [30.0, 0.0], [-6.0, 14.0]], 0.1, Continuity::G1),
    ];
    let d = Document::default();
    let mut wrong = Vec::new();
    for (t, share, contact) in triangles {
        let at = t.map(|[x, y]| Point2::new(x, y));
        let outline = (0..3)
            .map(|k| scx_planar::Segment::line(at[k], at[(k + 1) % 3]))
            .collect();
        let region = scx_planar::Region::new(outline, Vec::new(), d.resolution()).unwrap();
        let frame =
            scx_num::frame::Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let plane = scx_surface::Surface::Plane(scx_surface::Plane::new(frame));
        let bound = scx_make::Bound::Region(region);
        let planar = scx_make::face(&plane, &bound, &mut PlainCx::new().cx(&d))
            .unwrap()
            .body;
        let want = crown(&planar, share, contact, Proofs::Prove).unwrap();
        let places = [[1, 1, 1], [3, 1, 1], [1, 3, 1], [1, 1, 3]].map(|w: [i32; 3]| {
            let all = f64::from(w.iter().sum::<i32>());
            [0, 1].map(|d| (0..3).map(|k| f64::from(w[k]) * t[k][d]).sum::<f64>() / all)
        });
        // Every line first, both ways round, and each of the four sides as the point.
        for k in 0..6 {
            let (start, back, place) = (k % 3, k >= 3, k % 4);
            let b = crown(&sheet(t, start, back, place), share, contact, Proofs::Prove).unwrap();
            let off = places
                .iter()
                .map(|&q| (height(&b, q) - height(&want, q)).abs())
                .fold(0.0, f64::max);
            // Two fits of one dome, each within 1e-4 of its height.
            if off > 2e-4 * height(&want, places[0]).abs() {
                wrong.push(format!("{t:?} {start}, back {back}, side {place}: {off}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{}: {wrong:#?}", wrong.len());
}

/// The flat sheet between two arcs that meet at both ends, with two collapsed sides.
fn lens() -> Brep {
    // Radius 25, 20 apart: each arc rises 5 above the chord from (-15, 0) to (15, 0).
    let arc = |up: f64| {
        let centre = Point3::new(0.0, -20.0 * up, 0.0);
        let half = scx_num::fmath::atan2(15.0, 20.0);
        // Both run from (15, 0) to (-15, 0).
        PatchSide::new(
            circle(centre, up, 25.0),
            Extent1d::new(-half, half).unwrap(),
        )
    };
    scx_make::loft_curves(
        &[arc(1.0), arc(-1.0)],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The edges of `b` collapsed to a point.
fn collapsed(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| matches!(e.shape(), EdgeShape::Collapsed))
        .map(scx_brep::Edge::id)
        .collect()
}

/// `b` with the one use of its collapsed `edge` cut in the middle into two that follow each
/// other, one each way, the first against the edge where `against`. The path in uv is the same.
fn split(b: &Brep, edge: EdgeId, against: bool) -> Brep {
    use scx_curve::{Curve2, Line2};
    use scx_num::frame::Sense::{Forward, Reversed};
    let face = b.faces().next().unwrap();
    let uses = &face.record().loops[0].uses;
    let k = uses.iter().position(|u| u.edge == edge).unwrap();
    let UseGeom::Pcurve { curve, interval } = &uses[k].geom else {
        unreachable!("a collapsed side runs along the face's border")
    };
    let [lo, hi] = [interval.min(), interval.max()].map(|t| curve.point(t));
    let (from, to) = match uses[k].sense {
        Forward => (lo, hi),
        Reversed => (hi, lo),
    };
    let middle = from + (to - from) * 0.5;
    let half = (middle - from).length();
    let part = |sense, [a, b]: [Point2; 2]| {
        let line = Line2::new(a, (b - a) * (1.0 / half)).unwrap();
        let geom = UseGeom::Pcurve {
            curve: Curve2::Line(line),
            interval: Extent1d::new(0.0, half).unwrap(),
        };
        EdgeUse::new(edge, sense, geom)
    };
    let parts = if against {
        [part(Reversed, [middle, from]), part(Forward, [middle, to])]
    } else {
        [part(Forward, [from, middle]), part(Reversed, [to, middle])]
    };
    let d = Document::default();
    let mut draft = b.edit();
    draft
        .edit_face(face.id(), |rec| {
            rec.loops[0].uses.splice(k..=k, parts);
        })
        .unwrap();
    let cut = draft.finish(&d).unwrap().0;
    let said = scx_check::check(&cut, &mut PlainCx::new().cx(&d), scx_check::Scope::Full).unwrap();
    assert_eq!(said.class, scx_check::Class::Sheet);
    assert!(
        said.list.is_empty() && said.undecided.is_empty(),
        "{said:?}"
    );
    let passes = cut.faces().next().unwrap().record().loops[0].uses.len();
    assert_eq!(
        (cut.edges().len(), passes),
        (b.edges().len(), uses.len() + 1)
    );
    cut
}

/// A collapsed side whose one edge the loop uses twice in a row is no side either: the crown is
/// the very one of the sheet with the one use. So on each of the four sides, whichever way the
/// first use runs, in both modes; and between two arcs with either point's side cut, or both.
#[test]
fn a_crown_past_a_point_used_twice() {
    let same = |cut: &Brep, whole: &Brep, share: f64, what: &str| {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let [b, want] = [cut, whole].map(|s| {
                crown(s, share, Continuity::G1, proofs).unwrap_or_else(|e| panic!("{what}: {e:?}"))
            });
            assert!(collapsed(&b).is_empty(), "{what}");
            assert_eq!(b.vertices().len(), want.vertices().len(), "{what}");
            assert_eq!(curves(&b), curves(whole), "{what}");
            let [f, g] = [&b, &want].map(|s| s.faces().next().unwrap().surface().clone());
            assert!(f == g, "{what}: another dome");
        }
    };
    for place in 0..4 {
        let flat = sheet(EQUILATERAL, place % 3, place == 3, place);
        let [point] = collapsed(&flat)[..] else {
            unreachable!("one side is a point")
        };
        for against in [true, false] {
            let cut = split(&flat, point, against);
            same(&cut, &flat, 0.2, &format!("side {place}, {against}"));
        }
    }
    let flat = lens();
    let [one, other] = collapsed(&flat)[..] else {
        unreachable!("two sides are points")
    };
    let cut = split(&flat, one, true);
    same(&cut, &flat, 0.5, "the first point");
    same(&split(&cut, other, false), &flat, 0.5, "both points");
    same(&split(&flat, other, true), &flat, 0.5, "the second point");
}

/// Two arcs that meet at both ends make a sheet with two collapsed sides; it is crowned too.
#[test]
fn a_crown_over_two_arcs_that_meet() {
    let flat = lens();
    assert_eq!((flat.edges().len(), curves(&flat).len()), (4, 2));
    let b = crown(&flat, 0.5, Continuity::G1, Proofs::Prove).unwrap();
    assert_eq!((b.edges().len(), b.vertices().len()), (2, 2));
    // The box is 30 by 10.
    let high = 0.51 * 1000.0_f64.sqrt();
    let h = height(&b, [0.0, 0.0]);
    assert!((h.abs() / high - 1.0).abs() < 5e-4, "{h}, not {high}");
}

/// A face that runs round from its rim to a pole has a seam, which its loop runs up and down again.
/// That is no outline to crown, and it is refused by name.
#[test]
fn a_crown_on_a_face_with_a_seam_and_a_pole_is_refused_by_name() {
    let r = scx_num::units::Length::from_mm(10.0);
    let sphere = scx_surface::Sphere::new(
        scx_num::frame::Frame::WORLD,
        r,
        scx_num::frame::Sense::Forward,
    );
    let half = scx_num::extent2d::Extent2d::from_bounds(0.0, 0.5, 1.0, 1.0).unwrap();
    let dish = scx_make::face(
        &scx_surface::Surface::Sphere(sphere.unwrap()),
        &scx_make::Bound::Box(half),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    assert_eq!((dish.edges().len(), curves(&dish).len()), (3, 2));
    let e = crown(&dish, 0.5, Continuity::G1, Proofs::Prove).unwrap_err();
    assert!(
        matches!(
            e,
            RepairError::Cause(RepairCause::Patch(PatchCause::NotOneLoop { .. }))
        ),
        "{e:?}"
    );
}

/// Without the work for its four sides, with that alone, or with the stop set, a crown ends as
/// exhausted or cancelled; with exactly the work it reports, it is made.
#[test]
fn a_crown_over_three_lines_ends_with_its_budget_and_its_stop() {
    let (d, flat) = (Document::default(), sheet(EQUILATERAL, 0, false, 0));
    let with = |limit: u64, stopped: bool| {
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
        crown_sheet(&flat, 0.5, Continuity::G1, &mut cx)
    };
    let work = with(u64::MAX, false).unwrap().done.report.work;
    assert!(work > 4, "{work}");
    assert!(with(work, false).is_ok());
    for short in [0, 3, 4] {
        let e = with(short, false).unwrap_err();
        assert!(matches!(e, RepairError::Exhausted { .. }), "{short}: {e:?}");
    }
    let e = with(work, true).unwrap_err();
    assert!(matches!(e, RepairError::Cancelled), "{e:?}");
}
