// Written for solidcorex. Apache-2.0.
//! Lofts whose wall runs through its own axis between the sections (PF7644): squares or circles
//! on one axis with a narrow one near the first. The skin's width is one cubic in the
//! parameter up the loft. Where it goes through 0 and back the wall is made again, or as a sheet
//! refused by name. Where it comes
//! down to 0 to the last digit nothing tells whether the wall touches itself, and it is built and
//! owes its neck. One that stays wider than that, however little, is a loft like another. Where the
//! sections are turned half round to each other the body is two lobes that share one vertex, with a
//! warning there (PF7206).

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::{PI, SQRT_2};

use scx_brep::op::{Outcome as _, PlainCx, Scratch, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId, Located, Locus};
use scx_check::{Finding, Scope, Undecided, check};
use scx_curve::{Circle, Curve, Line};
use scx_make::loft::{
    Crossed, Leave, Loft, LoftEnd, LoftError, LoftFaces, LoftRefusal, LoftRules, Section,
    SectionPoint, loft, loft_capped, loft_capped_loops, loft_sheet, loft_sheet_with_ends,
    loft_to_point, loft_uncapped,
};
use scx_make::{Made, MakeError, PatchSide, Record, nurbs_sheet};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::Segment;
use scx_surface::Surface;

/// The heights of the three sections.
const HEIGHTS: [f64; 3] = [0.0, 2.0, 40.0];

fn level(z: f64) -> Frame {
    let (up, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    Frame::new(Point3::new(0.0, 0.0, z), up, x).unwrap()
}

/// The corners of a square `wide`, turned by `angle` about the axis.
fn square(z: f64, wide: f64, angle: f64) -> Section {
    let h = 0.5 * wide;
    let (s, c) = fmath::sin_cos(angle);
    let p = [(h, h), (-h, h), (-h, -h), (h, -h)]
        .map(|(x, y)| Point2::ORIGIN + Vec2::new(x * c - y * s, x * s + y * c));
    let sides = (0..4).map(|i| Segment::line(p[i], p[(i + 1) % 4]));
    Section::new(level(z), sides.collect())
}

fn made(sections: &[Section]) -> Result<Brep, LoftRefusal> {
    whole(sections).map(|m| m.body)
}

fn whole(sections: &[Section]) -> Result<Made<LoftFaces>, LoftRefusal> {
    whole_as(sections, &Loft::new(LoftRules::as_saved()))
}

fn whole_as(sections: &[Section], how: &Loft) -> Result<Made<LoftFaces>, LoftRefusal> {
    let doc = Document::default();
    match loft(sections, how, &mut PlainCx::new().cx(&doc)) {
        Ok(m) => Ok(m),
        Err(MakeError::Loft(LoftError::Refused(r))) => Err(r),
        Err(e) => unreachable!("{e:?}"),
    }
}

/// `m` is two lobes that share a vertex at `at` and nothing else: warned of there, and the one
/// thing the full check finds. Its volume is `truth`, a sum of parts none of which is below 0, so
/// neither lobe is inside out.
fn pinched_at<R: Record>(m: &Made<R>, at: Point3, truth: f64, faces: usize) {
    let open = pinched_but_for(m, at, truth, faces);
    assert!(open.is_empty(), "{open:?}");
}

/// [`pinched_at`], but for the pairs of faces the check does not decide.
fn pinched_but_for<R: Record>(m: &Made<R>, at: Point3, truth: f64, faces: usize) -> Vec<Undecided> {
    let named: Vec<(Entity, Point3)> = m
        .warnings()
        .iter()
        .filter_map(|w| match w.kind {
            WarningKind::Pinched { at: [x, y, z] } => {
                Some((w.entity, Point3::new(x.mm(), y.mm(), z.mm())))
            }
            _ => None,
        })
        .collect();
    let [(Entity::Vertex(v), p)] = named[..] else {
        unreachable!("{:?}", m.warnings())
    };
    assert!(p.distance(at) < 1e-5, "{p:?} {at:?}");
    assert_eq!(m.body.vertex(v).unwrap().point(), p);
    assert_eq!(m.body.faces().len(), faces);
    let got = volume_of(&m.body);
    assert!((got - truth).abs() < 1e-6, "{got} {truth}");
    let doc = Document::default();
    let found = check(&m.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    let only = matches!(found.list[..], [Finding::VertexNotManifold { vertex, .. }] if vertex == v);
    assert!(only, "{:?}", found.list);
    found.undecided
}

fn squares(widths: [f64; 3], angle: f64) -> Result<Brep, LoftRefusal> {
    made(&[0, 1, 2].map(|k| square(HEIGHTS[k], widths[k], angle)))
}

/// Where the middle section of the squares `w` wide is: all four corners go the same way.
fn middle(w: [f64; 3]) -> f64 {
    let step = |k: usize| {
        fmath::hypot(
            0.5 * (w[k + 1] - w[k]) * SQRT_2,
            HEIGHTS[k + 1] - HEIGHTS[k],
        )
    };
    step(0) / (step(0) + step(1))
}

/// The cubic with `y` at 0, `s` and 1 that leaves 0 straight toward its value at `s`, by its
/// coefficients: the quadratic would go below the first section's plane, and the loft leaves its
/// first section along the chord then.
fn cubic(y: [f64; 3], s: f64) -> [f64; 4] {
    let way = (y[1] - y[0]) / s;
    // Square and cube are 0 together at `s`, and make up the rest at 1.
    let rest = (y[2] - y[0] - way) / (1.0 - s);
    [y[0], way, -s * rest, rest]
}

fn at(c: [f64; 4], t: f64) -> f64 {
    c.iter().rev().fold(0.0, |sum, c| sum * t + c)
}

/// The least width between the sections, at the far root of the cubic's derivative.
fn narrowest(w: [f64; 3]) -> f64 {
    let c = cubic(w, middle(w));
    let (a, b) = (3.0 * c[3], 2.0 * c[2]);
    let root = (b * b - 4.0 * a * c[1]).sqrt();
    let turn = |sign: f64| 0.5 * (sign * root - b) / a;
    at(c, turn(1.0)).min(at(c, turn(-1.0)))
}

/// The integral of the width squared over the height, of degree 8: exact by five Gauss points.
fn truth(w: [f64; 3]) -> f64 {
    let s = middle(w);
    let (wide, high) = (cubic(w, s), cubic(HEIGHTS, s));
    let slope = [high[1], 2.0 * high[2], 3.0 * high[3], 0.0];
    let of = |t: f64| fmath::powi(at(wide, t), 2) * at(slope, t);
    let pair = |x: f64, g: f64| 0.5 * g * (of(0.5 - 0.5 * x) + of(0.5 + 0.5 * x));
    let (r, q) = (2.0 * (10.0_f64 / 7.0).sqrt(), 13.0 * 70.0_f64.sqrt());
    64.0 / 225.0 * of(0.5)
        + pair((5.0 - r).sqrt() / 3.0, (322.0 + q) / 900.0)
        + pair((5.0 + r).sqrt() / 3.0, (322.0 - q) / 900.0)
}

fn volume_of(body: &Brep) -> f64 {
    volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn a_square_waist_that_stays_open_is_built() {
    for (middle, open, holds) in [(12.0, 0.207, 11776.794), (14.0, 1.808, 12461.739)] {
        let w = [40.0, middle, 36.0];
        assert!((narrowest(w) - open).abs() < 5e-4, "{}", narrowest(w));
        assert!((truth(w) - holds).abs() < 5e-4, "{}", truth(w));
        for angle in [0.0, 0.3] {
            let body = squares(w, angle).unwrap();
            let got = volume_of(&body);
            assert!((got - truth(w)).abs() < 1e-6, "{got} {}", truth(w));
            let doc = Document::default();
            let found = check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
            assert!(found.is_clean(), "{found:?}");
        }
    }
}

/// Spaced as the last, these would run through the axis and back. Their walls are made again, turned
/// or not (`loft_stack::a_wall_that_would_run_back_is_made_again` holds one's volume).
#[test]
fn a_square_waist_that_would_run_through_its_axis_is_made_again() {
    for (middle, holds) in [
        (10.0, 14_328.887_619_048),
        (8.0, 12_841.969_523_810),
        (4.0, 10_472.819_047_619),
    ] {
        let w = [40.0, middle, 36.0];
        assert!(narrowest(w) < -0.5, "{}", narrowest(w));
        for angle in [0.0, 0.3] {
            let body = squares(w, angle).unwrap();
            let got = volume_of(&body);
            assert!((got - holds).abs() < 1e-8 * holds, "{middle} {got}");
            let doc = Document::default();
            let found = check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
            assert!(found.is_clean(), "{found:?}");
        }
    }
}

/// The same waist above a point: how wide the square is where it is turned over is read from the
/// last section, the first having no width. The place is told as one, too.
#[test]
fn a_waist_above_a_point_says_how_wide_it_is_turned_over() {
    let side = |a: Point3, b: Point3| {
        let on = Extent1d::new(0.0, 1.0).unwrap();
        PatchSide::new(Curve::Line(Line::new(a, b - a).unwrap()), on)
    };
    let ring = |z: f64, w: f64| {
        let h = 0.5 * w;
        let p = [[-h, -h], [h, -h], [h, h], [-h, h]].map(|[x, y]| Point3::new(x, y, z));
        (0..4)
            .map(|i| side(p[i], p[(i + 1) % 4]))
            .collect::<Vec<_>>()
    };
    let depth = |sections: &[Vec<PatchSide>]| {
        let doc = Document::default();
        let e = loft_capped(
            sections,
            3,
            LoftRules::as_saved(),
            &mut PlainCx::new().cx(&doc),
        )
        .map(|m| m.body);
        let e = e.unwrap_err();
        let MakeError::Loft(LoftError::Refused(LoftRefusal::WallsCross {
            how: Crossed::Centre,
            place,
            by,
            ..
        })) = e
        else {
            panic!("{e:?}");
        };
        assert_eq!(e.loci(), [Locus::Point(place)]);
        assert!(fmath::hypot(place.x, place.y) < 1e-6, "{place:?}");
        by
    };
    // A point is a section 1e-7 wide.
    let tip = |z: f64| ring(z, 1e-7);
    let mut sections = [
        tip(-20.0),
        ring(0.0, 40.0),
        ring(2.0, 4.0),
        ring(40.0, 36.0),
    ];
    let by = depth(&sections);
    // The same solid from the top down, measured from its wide end.
    sections.reverse();
    let want = depth(&sections);
    assert!(by > 1.0 && (by - want).abs() < 1e-6 * want, "{by} {want}");
}

/// The width that comes down to 0 to the last digit, and goes up again on the same side: whether it
/// touches, misses or crosses is not told, so it is built and says so.
#[test]
fn a_square_waist_that_touches_its_axis_owes_its_neck() {
    let (mut shut, mut open) = (10.0, 12.0);
    for _ in 0..60 {
        let mid = f64::midpoint(shut, open);
        if narrowest([40.0, mid, 36.0]) < 0.0 {
            shut = mid;
        } else {
            open = mid;
        }
    }
    let waist = [40.0, open, 36.0];
    let body = squares(waist, 0.0).unwrap();
    let got = volume_of(&body);
    assert!((got - truth(waist)).abs() < 1e-6, "{got} {}", truth(waist));
    assert!(owes_its_neck(&body), "{:?}", body.noted());
    // Narrower by a millionth it crosses, and wider by one it is open and a loft like another:
    // neither is taken for a point because it is small.
    let past = squares([40.0, open - 1e-6, 36.0], 0.3).err();
    let crosses = matches!(
        past,
        Some(LoftRefusal::WallsCross {
            how: Crossed::Centre,
            ..
        })
    );
    assert!(crosses, "{past:?}");
    for more in [1e-6, 2e-3] {
        let wide = [40.0, open + more, 36.0];
        assert!(narrowest(wide) > 0.4 * more, "{}", narrowest(wide));
        let body = squares(wide, 0.0).unwrap();
        let got = volume_of(&body);
        assert!((got - truth(wide)).abs() < 1e-6, "{got} {}", truth(wide));
        assert!(!owes_its_neck(&body), "{more} {:?}", body.noted());
    }
}

fn owes_its_neck(body: &Brep) -> bool {
    body.noted().contains(&Basis::Sampled {
        owed: Owed::LoftNeck,
    })
}

fn circle(z: f64, r: f64) -> Section {
    let c = Segment::circle(Point2::ORIGIN, r, Sense::Forward);
    Section::new(level(z), vec![c])
}

/// Every slice of a round wall is a circle, on which side of its centre no area tells. The wall made
/// again stays on one side of it (`loft_stack::a_wall_that_would_run_back_is_made_again` holds the
/// volume), with its caps or without.
#[test]
fn a_round_waist_that_would_run_through_its_axis_is_made_again() {
    for r in [2.0, 4.0, 12.0] {
        let of = [circle(0.0, 20.0), circle(2.0, r), circle(40.0, 18.0)];
        let doc = Document::default();
        let open = loft_uncapped(
            &of,
            &Loft::new(LoftRules::as_saved()),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        for body in [&made(&of).unwrap(), &open.body] {
            let found = check(body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
            assert!(found.is_clean(), "{r} {found:?}");
        }
    }
}

/// A circle that a connector matches half a turn round: the scale of the slices goes from 1 to
/// less than 0 once, through one point, with a lobe on either side of it. The connector asks for
/// the half turn. Where a circle starts does not (issue #637).
#[test]
fn a_circle_turned_half_round_is_two_lobes() {
    for (r, first, last) in [
        ([20.0, 15.0, -18.0], 1.0, -1.0),
        ([20.0, -15.0, -18.0], -1.0, -1.0),
    ] {
        let round = |z: f64, r: f64, way: f64| {
            let at = Point2::new(way * r, 0.0);
            let c = Segment::circle_seamed_at(Point2::ORIGIN, r, at, Sense::Forward).unwrap();
            Section::new(level(z), vec![c])
        };
        let sections = [
            circle(0.0, 20.0),
            round(20.0, 15.0, first),
            round(40.0, 18.0, last),
        ];
        let starts = vec![
            SectionPoint {
                segment: 0,
                fraction: 0.0,
            };
            3
        ];
        let m = whole_as(
            &sections,
            &Loft::new(LoftRules::as_saved()).with_connectors(vec![starts]),
        )
        .unwrap();
        // The middle section is at the mean, over the net's five points on a circle and its four
        // corners off it, of the first step's share.
        let share = |out: f64| {
            let step = |k: usize| fmath::hypot(out * (r[k + 1] - r[k]), 20.0);
            step(0) / (step(0) + step(1))
        };
        let s = (5.0 * share(1.0) + 4.0 * share(SQRT_2)) / 9.0;
        let quadratic = |y: [f64; 3]| {
            let way = (y[1] - y[0]) / s;
            let c = (y[2] - y[0] - way) / (1.0 - s);
            [y[0], way - c * s, c]
        };
        let (wide, high) = (quadratic(r), quadratic([0.0, 20.0, 40.0]));
        let of = |t: f64| {
            let w = wide[0] + t * (wide[1] + t * wide[2]);
            PI * w * w * (high[1] + 2.0 * t * high[2])
        };
        // Of degree 5: exact by three Gauss points.
        let x = 0.5 * 0.6_f64.sqrt();
        let truth = (5.0 * of(0.5 - x) + 8.0 * of(0.5) + 5.0 * of(0.5 + x)) / 18.0;
        // Where the width goes through 0.
        let root = (wide[1] * wide[1] - 4.0 * wide[2] * wide[0]).sqrt();
        let t = [root, -root]
            .map(|q| 0.5 * (q - wide[1]) / wide[2])
            .into_iter()
            .find(|t| (0.0..1.0).contains(t))
            .unwrap();
        let up = high[0] + t * (high[1] + t * high[2]);
        pinched_at(&m, Point3::new(0.0, 0.0, up), truth, 4);
    }
}

/// On to a point through a neck. The scale is the quadratic that is 1 and 0.01 at the sections, the
/// second at `s` across, and 0 at the point: `(1 - v)(1 - c v)`, 0 at `v = 1 / c` too, and the lobe
/// past it ends in the point. The slices, of area `A` at first, hold `A` times the integral of the
/// scale squared over the height.
#[test]
fn a_loft_through_a_neck_to_a_point_is_two_lobes() {
    let rect = |z: f64, a: f64| {
        let p = [(a, 0.5 * a), (-a, 0.5 * a), (-a, -0.5 * a), (a, -0.5 * a)]
            .map(|(x, y)| Point2::new(x, y));
        let sides = (0..4).map(|i| Segment::line(p[i], p[(i + 1) % 4]));
        Section::new(level(z), sides.collect())
    };
    // The second section by the ways of the net's points, `out` from the middle at first.
    let share = |out: f64| {
        let (a, b) = (
            fmath::hypot(0.99 * out, 10.0),
            fmath::hypot(0.01 * out, 2.0),
        );
        a / (a + b)
    };
    // Five of a circle's are on it and four at the corners about it.
    let round = (5.0 * share(10.0) + 4.0 * share(10.0 * SQRT_2)) / 9.0;
    let rects = || [rect(0.0, 10.0), rect(10.0, 0.1)];
    let circles = || [circle(0.0, 10.0), circle(10.0, 0.1)];
    // Far to the side it is by the heights, 10 of 12.
    for (sections, area, faces, out, s) in [
        (rects(), 200.0, 9, 0.0, share(10.0 * 1.25_f64.sqrt())),
        (circles(), 100.0 * PI, 3, 0.0, round),
        (rects(), 200.0, 9, 40.0, 5.0 / 6.0),
        (circles(), 100.0 * PI, 3, 40.0, 5.0 / 6.0),
    ] {
        let to = Point3::new(out, 0.0, 12.0);
        let doc = Document::default();
        let m = loft_to_point(&sections, to, LoftEnd::Free, &mut PlainCx::new().cx(&doc)).unwrap();
        // By their coefficients from the square down: `y` at 0, `s` and 1.
        let quadratic = |y: [f64; 3]| {
            let way = (y[1] - y[0]) / s;
            let c = (y[2] - y[0] - way) / (1.0 - s);
            [c, way - c * s, y[0]]
        };
        let of = |[a, b, c]: [f64; 3], v: f64| (a * v + b) * v + c;
        let scale = quadratic([1.0, 0.01, 0.0]);
        let (side, high) = (quadratic([0.0, 0.0, out]), quadratic([0.0, 10.0, 12.0]));
        let v = 1.0 / scale[0];
        let place = Point3::new(of(side, v), 0.0, of(high, v));
        // Of degree 5: exact by three Gauss points.
        let slab = |v: f64| {
            let k = of(scale, v);
            k * k * (2.0 * high[0] * v + high[1])
        };
        let x = 0.5 * 0.6_f64.sqrt();
        let truth = area * (5.0 * slab(0.5 - x) + 8.0 * slab(0.5) + 5.0 * slab(0.5 + x)) / 18.0;
        let open = pinched_but_for(&m, place, truth, faces);
        beside_the_point(&m.body, &open, faces);
        // Curve by curve it is the same loft, its curves lines and circles or their NURBS forms.
        for nurbs in [false, true] {
            let side = |z: f64, a: f64| match faces {
                9 => rectangle(z, a, nurbs),
                _ => ring(z, a, nurbs),
            };
            let (first, second) = (side(0.0, 10.0), side(10.0, 0.1));
            let last = dot(to, first.len());
            let sides = vec![first, second, last];
            let back = from_the_other_end(&sides);
            for sides in [sides, back] {
                let m = loft_capped(
                    &sides,
                    3,
                    LoftRules::as_saved(),
                    &mut PlainCx::new().cx(&doc),
                )
                .unwrap();
                let also = pinched_but_for(&m, place, truth, faces);
                beside_the_point(&m.body, &also, faces);
            }
        }
    }
}

/// The square lobes are thin at the point, 0.006 wide at a distance of 1 from it far to the side,
/// and the check does not decide some of their walls that share an edge into it, how many of them
/// with the way the loft is drawn (PF8101). No pair of the two lobes, no two opposite walls and
/// nothing of the round ones is left open.
fn beside_the_point(body: &Brep, open: &[Undecided], faces: usize) {
    assert!(open.is_empty() || faces == 9, "{open:?}");
    for pair in open {
        let Undecided::SsiRefused { a, b, .. } = *pair else {
            unreachable!("{pair:?}")
        };
        let edges = |f| -> Vec<_> {
            let face = body.face(f).unwrap();
            face.loops()
                .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
                .collect()
        };
        let (ea, eb) = (edges(a), edges(b));
        assert!(ea.iter().any(|e| eb.contains(e)), "{pair:?}");
    }
}

/// A dome of squares to a point, whose height runs past the point's plane and comes back: no end
/// leaves toward its neighbour, for the point is none, whichever of the ends it is. The widths and
/// the heights are quadratics through the sections, spaced by the ways of the corners.
#[test]
fn a_dome_to_a_point_is_one_loft_from_either_end() {
    let (wide, high) = ([60.0, 2700.0_f64.sqrt(), 0.0], [0.0, 15.0, 30.0]);
    let way = |k: usize| fmath::hypot((wide[k + 1] - wide[k]) * 0.5 * SQRT_2, 15.0);
    let s = way(0) / (way(0) + way(1));
    // By the coefficients from the square down.
    let through = |y: [f64; 3]| {
        let first = (y[1] - y[0]) / s;
        let c = (y[2] - y[0] - first) / (1.0 - s);
        [c, first - c * s, y[0]]
    };
    let ([a, b, c], [d, e, _]) = (through(wide), through(high));
    let slab = |v: f64| fmath::powi((a * v + b) * v + c, 2) * (2.0 * d * v + e);
    // Of degree 5: exact by three Gauss points.
    let x = 0.5 * 0.6_f64.sqrt();
    let truth = (5.0 * slab(0.5 - x) + 8.0 * slab(0.5) + 5.0 * slab(0.5 + x)) / 18.0;
    let doc = Document::default();
    let tip = Point3::new(0.0, 0.0, 30.0);
    let given = [square(0.0, wide[0], 0.0), square(15.0, wide[1], 0.0)];
    let plain = loft_to_point(&given, tip, LoftEnd::Free, &mut PlainCx::new().cx(&doc)).unwrap();
    let mut bodies = vec![plain.body];
    for nurbs in [false, true] {
        let side = |z: f64, w: f64| -> Vec<PatchSide> {
            let h = 0.5 * w;
            let p = [[h, h, z], [-h, h, z], [-h, -h, z], [h, -h, z]];
            (0..4)
                .map(|i| straight(p[i], p[(i + 1) % 4], nurbs))
                .collect()
        };
        let sides = vec![side(0.0, wide[0]), side(15.0, wide[1]), dot(tip, 4)];
        let back = from_the_other_end(&sides);
        for sides in [sides, back] {
            let m = loft_capped(
                &sides,
                3,
                LoftRules::as_saved(),
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap();
            bodies.push(m.body);
        }
    }
    for body in bodies {
        let got = volume_of(&body);
        assert!((got - truth).abs() < 1e-9 * truth, "{got} {truth}");
        let found = check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{found:?}");
    }
}

/// A second section a little out of the first one's proportion, 0.1 by 0.05000005 for 10 by 5: the
/// two widths come down to 0 one just after the other, and are written as one point. Drawing the row together there moves the first lobe all along, and the wire inside it by
/// some of that: the certificate's bound covers it, and the neck is owed.
#[test]
fn a_neck_out_of_proportion_says_how_far_it_moved_the_section() {
    let rect = |z: f64, a: f64, b: f64| {
        let p = [(a, b), (-a, b), (-a, -b), (a, -b)].map(|(x, y)| Point2::new(x, y));
        let sides = (0..4).map(|i| Segment::line(p[i], p[(i + 1) % 4]));
        Section::new(level(z), sides.collect())
    };
    let of = |b: f64| {
        let doc = Document::default();
        let sections = [rect(0.0, 10.0, 5.0), rect(10.0, 0.1, b)];
        let to = Point3::new(0.0, 0.0, 12.0);
        let m = loft_to_point(&sections, to, LoftEnd::Free, &mut PlainCx::new().cx(&doc)).unwrap();
        let warned = |w: &&scx_brep::op::Warning| matches!(w.kind, WarningKind::Pinched { .. });
        assert_eq!(m.warnings().iter().filter(warned).count(), 1);
        // How far the walls' row at the section's height is from the section.
        let (mut far, mut walls) = (0.0_f64, 0);
        for f in m.body.faces() {
            let Surface::Nurbs(n) = f.surface() else {
                continue;
            };
            let dom = n.domain();
            let at =
                |u: f64, v: f64| Point3::from_array(n.point([u, v], [Approach::Above; 2]).unwrap());
            let (mut lo, mut hi) = (dom.y_min(), dom.y_max());
            if at(dom.x_min(), lo).z > 1.0 {
                continue;
            }
            walls += 1;
            // Every row is level, before the neck and after it alike.
            for _ in 0..80 {
                let mid = f64::midpoint(lo, hi);
                if at(dom.x_min(), mid).z < 10.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            for k in 0..=64 {
                let p = at(
                    dom.x_min() + (dom.x_max() - dom.x_min()) * f64::from(k) / 64.0,
                    lo,
                );
                let (x, y) = (p.x.abs() - 0.1, p.y.abs() - b);
                // From the rectangle's boundary, inside it or outside.
                let d = if x <= 0.0 && y <= 0.0 {
                    -x.max(y)
                } else {
                    fmath::hypot(x.max(0.0), y.max(0.0))
                };
                far = far.max(d);
            }
        }
        assert_eq!(walls, 4);
        let bound = m.faces.certificate.through;
        assert!(far <= bound + 1e-14, "{far} {bound}");
        (far, bound, owes_its_neck(&m.body))
    };
    let (far, bound, owes) = of(0.050_000_05);
    assert!(far > 1e-10 && bound < 1e-6 && owes, "{far} {bound} {owes}");
    let (_, bound, owes) = of(0.05);
    assert!(bound < 1e-11 && !owes, "{bound} {owes}");
}

/// `c` over `[a, b]` as it is, or `twin`, its NURBS form over all of itself.
fn side(c: Curve, [a, b]: [f64; 2], twin: Option<NurbsCurve<3>>) -> PatchSide {
    match twin {
        Some(n) => {
            let on = n.domain();
            PatchSide::new(Curve::Nurbs(n.into()), on)
        }
        None => PatchSide::new(c, Extent1d::new(a, b).unwrap()),
    }
}

/// The circle [`circle`] is, on the axis at `z`, or the four conics it is made of; below 0, `r`
/// starts it on the other side.
fn ring(z: f64, r: f64, nurbs: bool) -> Vec<PatchSide> {
    let x = Vec3::new(r.signum(), 0.0, 0.0);
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, x).unwrap();
    let c = Circle::new(frame, Length::from_mm(r.abs()), Sense::Forward).unwrap();
    vec![side(
        Curve::Circle(c),
        [0.0, 2.0 * PI],
        nurbs.then(|| quarters(z, r, 4)),
    )]
}

/// So many quarters of the circle of radius `r` on the axis at `z`, from `(r, 0)`.
fn quarters(z: f64, r: f64, count: usize) -> NurbsCurve<3> {
    let way = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
    ];
    let all = 2 * count + 1;
    let points = (0..all).map(|k| [r * way[k % 8][0], r * way[k % 8][1], z]);
    let weights = (0..all).map(|k| if k % 2 == 0 { 1.0 } else { 0.5 * SQRT_2 });
    let knots = [0.0]
        .into_iter()
        .chain((0..=count).flat_map(|k| [k as f64; 2]))
        .chain([count as f64]);
    let knots = KnotVector::new(2, knots.collect()).unwrap();
    NurbsCurve::new(knots, points.collect(), Some(weights.collect())).unwrap()
}

/// The line from `a` to `b`, or its NURBS form.
fn straight(a: [f64; 3], b: [f64; 3], nurbs: bool) -> PatchSide {
    let twin = || {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        NurbsCurve::new(knots, vec![a, b], None).unwrap()
    };
    let (p, q) = (Point3::from_array(a), Point3::from_array(b));
    let c = Curve::Line(Line::new(p, q - p).unwrap());
    side(c, [0.0, 1.0], nurbs.then(twin))
}

/// A rectangle `2 a` by `a` about the axis at `z`.
fn rectangle(z: f64, a: f64, nurbs: bool) -> Vec<PatchSide> {
    let h = 0.5 * a;
    let p = [[a, h, z], [-a, h, z], [-a, -h, z], [a, -h, z]];
    (0..4)
        .map(|i| straight(p[i], p[(i + 1) % 4], nurbs))
        .collect()
}

/// The same loft from its other end: the sections in the other order, each run the other way, so
/// that they go round alike about the way it travels.
fn from_the_other_end(sections: &[Vec<PatchSide>]) -> Vec<Vec<PatchSide>> {
    let back = |s: &PatchSide| {
        let curve = match &s.curve {
            Curve::Line(l) => Curve::Line(l.reversed()),
            Curve::Circle(c) => Curve::Circle(c.reversed()),
            Curve::Nurbs(c) => Curve::Nurbs(c.reversed().into()),
            other => unreachable!("{other:?}"),
        };
        PatchSide::new(curve, s.interval.negated())
    };
    let turned = |s: &Vec<PatchSide>| s.iter().rev().map(back).collect();
    sections.iter().rev().map(turned).collect()
}

/// A section of so many curves, each the point `at`.
fn dot(at: Point3, curves: usize) -> Vec<PatchSide> {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(knots, vec![at.to_array(); 2], None).unwrap();
    let on = c.domain();
    vec![PatchSide::new(Curve::Nurbs(c.into()), on); curves]
}

fn crosses_its_centre<R>(made: &Result<Made<R>, MakeError>) -> bool {
    matches!(
        made,
        Err(MakeError::Loft(LoftError::Refused(
            LoftRefusal::WallsCross {
                how: Crossed::Centre,
                ..
            }
        )))
    )
}

/// The same lofts curve by curve (PF7906), round and square: refused as a sheet; capped, and as a
/// hole through a cylinder, the wall is made again, the hole's the same as the solid's. A waist that
/// stays open is built, of the same volume as [`loft`]'s.
#[test]
fn a_waist_through_its_axis_curve_by_curve_is_the_loft_s_too() {
    type Of = fn(f64, f64, bool) -> Vec<PatchSide>;
    let doc = Document::default();
    for (of, round) in [(ring as Of, true), (rectangle, false)] {
        for nurbs in [false, true] {
            let waist = |r: f64| {
                [
                    of(0.0, 20.0, nurbs),
                    of(8.0, r, nurbs),
                    of(40.0, 18.0, nurbs),
                ]
            };
            let through = waist(0.5);
            let capped = loft_capped(
                &through,
                3,
                LoftRules::as_saved(),
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap();
            let waist_holds = volume_of(&capped.body);
            let free = [Leave::default(); 2];
            let sheet = loft_sheet(&through, 3, free, &mut PlainCx::new().cx(&doc));
            assert!(crosses_its_centre(&sheet), "{round} {nurbs}");
            let holed: Vec<Vec<_>> = through
                .into_iter()
                .zip([0.0, 8.0, 40.0])
                .map(|(hole, z)| vec![ring(z, 50.0, nurbs), hole])
                .collect();
            let holed = loft_capped_loops(
                &holed,
                3,
                LoftRules::as_saved(),
                &mut PlainCx::new().cx(&doc),
            );
            let left = volume_of(&holed.unwrap().body);
            let whole = 2500.0 * 40.0 * PI;
            assert!(
                (left + waist_holds - whole).abs() < 1e-9 * whole,
                "{round} {nurbs}: {left} {waist_holds}"
            );

            let open = loft_capped(
                &waist(12.0),
                3,
                LoftRules::as_saved(),
                &mut PlainCx::new().cx(&doc),
            )
            .unwrap();
            if round {
                let same = [circle(0.0, 20.0), circle(8.0, 12.0), circle(40.0, 18.0)];
                let (got, want) = (volume_of(&open.body), volume_of(&made(&same).unwrap()));
                assert!((got - want).abs() < 1e-9 * want, "{nurbs} {got} {want}");
            }
            let found = check(&open.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
            assert!(found.is_clean(), "{round} {nurbs} {found:?}");
        }
    }
}

/// Sheets whose last section is turned half round come down to one point on the axis, whether they
/// are open or, their starts kept as given, closed: two sheets that share a vertex, warned of.
#[test]
fn a_sheet_turned_half_round_is_two_that_share_a_vertex() {
    let doc = Document::default();
    let arc = |z: f64, r: f64| {
        let c = quarters(z, r, 1);
        let on = c.domain();
        vec![PatchSide::new(Curve::Nurbs(c.into()), on)]
    };
    let open = |r: [f64; 3]| {
        let sides = [arc(0.0, r[0]), arc(20.0, r[1]), arc(40.0, r[2])];
        let free = [Leave::default(); 2];
        loft_sheet(&sides, 3, free, &mut PlainCx::new().cx(&doc))
    };
    assert!(crosses_its_centre(&open([20.0, 0.5, 60.0])));
    let round = [
        ring(0.0, 20.0, true),
        ring(20.0, 15.0, true),
        ring(40.0, -18.0, true),
    ];
    let ends = [LoftEnd::Free; 2];
    let closed = loft_sheet_with_ends(&round, ends, &mut PlainCx::new().cx(&doc));
    for m in [open([20.0, 15.0, -18.0]).unwrap(), closed.unwrap()] {
        let [w] = &*m.faces.warnings else {
            unreachable!("{:?}", m.faces.warnings)
        };
        let (Entity::Vertex(v), WarningKind::Pinched { at: [x, y, z] }) = (w.entity, w.kind) else {
            unreachable!("{w:?}")
        };
        let (at, p) = ([x.mm(), y.mm(), z.mm()], m.body.vertex(v).unwrap().point());
        assert_eq!(p.to_array(), at);
        assert!(at[0].abs() < 1e-9 && at[1].abs() < 1e-9, "{at:?}");
        assert!((20.0..40.0).contains(&at[2]), "{at:?}");
        assert_eq!(m.faces.faces.len(), 2);
        assert_eq!(m.body.faces().len(), 2);
        assert!(m.warnings().contains(w));
    }
}

/// A neck of slices that are copies to 5e-8 only, curve by curve: the certificate counts how far
/// drawing it together moved the skin, as [`loft_to_point`]'s does, and the neck is owed.
#[test]
fn a_neck_out_of_proportion_curve_by_curve_is_owed() {
    let of = |b: f64| {
        let p = [
            [0.1, b, 10.0],
            [-0.1, b, 10.0],
            [-0.1, -b, 10.0],
            [0.1, -b, 10.0],
        ];
        let second = (0..4).map(|i| straight(p[i], p[(i + 1) % 4], false));
        let sides = [
            rectangle(0.0, 10.0, false),
            second.collect(),
            dot(Point3::new(0.0, 0.0, 12.0), 4),
        ];
        let doc = Document::default();
        let m = loft_capped(
            &sides,
            3,
            LoftRules::as_saved(),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        assert_eq!(m.faces.warnings.len(), 1);
        (m.faces.certificate.through, owes_its_neck(&m.body))
    };
    let (bound, owes) = of(0.050_000_05);
    assert!(bound > 1e-10 && bound < 1e-6 && owes, "{bound} {owes}");
    let (bound, owes) = of(0.05);
    assert!(bound < 1e-11 && !owes, "{bound} {owes}");
}

/// A wall through its own axis, built where a loft is asked for with its folds: the full check
/// finds each of its faces drawn to a point at both places, whether the wall is one face across
/// its seam, four quarters or four sides (PF7679). One that stays open is clean.
#[test]
fn a_wall_through_its_axis_is_found_by_the_check() {
    type Of<'a> = &'a dyn Fn(f64, f64) -> Section;
    let quartered = |z: f64, r: f64| {
        let p = [(r, 0.0), (0.0, r), (-r, 0.0), (0.0, -r)].map(|(x, y)| Point2::new(x, y));
        let arc = |k: usize| Segment::arc(Point2::ORIGIN, p[k], p[(k + 1) % 4], Sense::Forward);
        Section::new(level(z), (0..4).map(arc).collect())
    };
    let sided = |z: f64, wide: f64| square(z, wide, 0.3);
    // The four arcs' walls, once crossed, take the full check long.
    for (of, walls, crossed) in [
        (&circle as Of<'_>, 1, Scope::Full),
        (&quartered, 4, Scope::Feature),
        (&sided, 4, Scope::Full),
    ] {
        for (r, places, scope) in [(4.0, 2, crossed), (12.5, 0, Scope::Full)] {
            let sections = [of(0.0, 20.0), of(2.0, r), of(40.0, 18.0)];
            let doc = Document::default();
            let how = Loft::new(LoftRules::as_saved()).with_folds(vec![1..3, 2..3, 3..3]);
            let m = loft(&sections, &how, &mut PlainCx::new().cx(&doc)).unwrap();
            let found = check(&m.body, &mut PlainCx::new().cx(&doc), scope).unwrap();
            let pinched: Vec<(FaceId, Point3)> = found
                .list
                .iter()
                .filter_map(|f| match *f {
                    Finding::FacePinched { face, at } => Some((face, at)),
                    _ => None,
                })
                .collect();
            assert_eq!(pinched.len(), places * walls, "{walls} {r} {found:?}");
            assert_eq!(found.is_clean(), places == 0, "{walls} {r} {found:?}");
            for (face, at) in pinched {
                assert!(m.faces.walls.contains(&face), "{face:?}");
                let off = fmath::hypot(at.x, at.y);
                assert!(off < 1e-9 && at.z > 2.0 && at.z < 40.0, "{at:?}");
            }
        }
    }
}

/// A strip `u (v^2 - 1/4)` wide at `(1.5 zone v, v^2)` is a point at `v = -1/2` and at `1/2`, 1.5
/// zones apart, between the same two edges. Nothing is across either edge, so there is no ring
/// round either point, and the one is not the other's (PF7679).
#[test]
fn two_points_of_one_strip_are_no_ring() {
    let doc = Document::default();
    let step = 1.5 * doc.resolution().zone().mm();
    // By the coefficients of `v^2 - 1/4`, `v` and `v^2` over [-1, 1].
    let rows = [(0.75, -1.0, 1.0), (-1.25, 0.0, -1.0), (0.75, 1.0, 1.0)];
    let points = [0.0, 1.0]
        .into_iter()
        .flat_map(|u| rows.map(|(x, y, z)| [u * x, step * y, z]))
        .collect();
    let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let across = KnotVector::new(2, vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0]).unwrap();
    let net = Net::new(2, 3, points).unwrap();
    let strip = NurbsSurface::new(along, across, net, None).unwrap();
    let mut signs: Vec<bool> = strip
        .slice_scale()
        .and_then(|s| s.signs())
        .unwrap()
        .iter()
        .filter_map(|c| c.sign)
        .collect();
    signs.dedup();
    assert_eq!(signs.len(), 3, "{signs:?}");
    let m = nurbs_sheet(strip, None, &mut PlainCx::new().cx(&doc)).unwrap();
    let found = check(&m.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    let pinched = |f: &Finding| matches!(f, Finding::FacePinched { .. });
    assert!(!found.list.iter().any(pinched), "{found:?}");
}
