// Written for solidcorex. Apache-2.0.
//! The pin's #28050 (`blend_room.rs`
//! `a_boss_foot_round_past_the_blocks_rim_is_trimmed_by_its_sides`, SolidCraft T-823's part):
//! a 40 x 60 x 20 block with a boss of radius 2.5 and height 10 on its top, centred 4 in from
//! its +x side and 4.5 from its -y side. The boss's foot round rolls on the top out to
//! `2.5 + r` from the axis, past the +x side's rim (4 from the axis) and, at `r = 4`, past the
//! -y side's too (4.5 from it). The round keeps its surface, and each side, a plane, is
//! continued up into the void to trim it: the whole ring less what lies past the sides.
//!
//! Pappus: the ring adds `2 pi A (2.5 + c r)`, `A = (1 - pi/4) r^2` its section,
//! `c = (10 - 3 pi) / (3 (4 - pi))` its centroid's offset from the foot over `r`. What lies
//! past the sides is the pin test's quadrature of the section's height times the angle past
//! them (4e5 midpoints), checked here by [`past_the_sides`], an independent quadrature.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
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

/// The block with the boss near its +x, -y corner, the boss's seam towards `seam` (+x: its
/// rail there past the rim; -x: on the top).
fn boss_near_the_rim(seam: f64) -> Brep {
    let doc = Document::default();
    let block = made::block(&Frame::WORLD, [mm(40.0), mm(60.0), mm(20.0)], &doc)
        .unwrap()
        .body;
    let frame = Frame::new(
        Point3::new(36.0, 4.5, 20.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(seam, 0.0, 0.0),
    )
    .unwrap();
    let boss = made::cylinder(&frame, mm(2.5), mm(10.0), &doc)
        .unwrap()
        .body;
    with_cx(|cx| boolean(&block, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The boss's foot: the edge whose middle lies on the circle of radius 2.5 about the axis at
/// `z = 20`.
fn foot(body: &Brep) -> EdgeId {
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let q = curve.point(interval.mid());
                (q.z - 20.0).abs() <= 1e-9
                    && (fmath::hypot(q.x - 36.0, q.y - 4.5) - 2.5).abs() <= 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 1, "one foot edge");
    found[0]
}

/// What of the round's ring of size `r` lies past the planes `x = 40` and `y = 0`, by an
/// independent quadrature: over `rho` from the foot `2.5` to `2.5 + r`, the section's height
/// `r - sqrt(r^2 - (rho - 2.5 - r)^2)` times `rho` times the angle of the circle of radius
/// `rho` about the axis past either plane (`2 acos(d / rho)` for each plane at distance `d`
/// less the arc past both), by Gauss-Legendre over panels split at `rho = 4` and `4.5`
/// where the angles start.
fn past_the_sides(r: f64) -> f64 {
    // the angle of the circle of radius `rho` past `x = 4` or `y = -4.5` (axis-relative)
    let angle = |rho: f64| -> f64 {
        let half = |d: f64| if rho > d { fmath::acos(d / rho) } else { 0.0 };
        let (a, b) = (half(4.0), half(4.5));
        // arcs about directions 0 (towards +x) and -pi/2 (towards -y), half-widths a and b
        let both = (a + b - PI / 2.0).max(0.0);
        2.0 * a + 2.0 * b - both
    };
    let height = |rho: f64| r - (r * r - fmath::powi(rho - 2.5 - r, 2)).max(0.0).sqrt();
    let f = |rho: f64| height(rho) * rho * angle(rho);
    let gl = gauss_legendre(32);
    // where the arcs past the two planes start to overlap: acos(4 / rho) + acos(4.5 / rho) =
    // pi / 2, rho^2 = 4^2 + 4.5^2
    let mut cuts = vec![2.5, 4.0, 4.5, fmath::hypot(4.0, 4.5), 2.5 + r];
    cuts.retain(|&c| c <= 2.5 + r);
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let mut sum = 0.0;
    // each piece starts where a square root does (the height's at the foot, an angle's at
    // its plane), so it is taken in `t` with `rho = a + (b - a) t^2`
    for w in cuts.windows(2) {
        let (a, b) = (w[0], w[1]);
        let panels = 16;
        let h = 1.0 / f64::from(panels);
        for p in 0..panels {
            let mid = (f64::from(p) + 0.5) * h;
            for &(x, wt) in &gl {
                let t = mid + x * h / 2.0;
                sum += wt * f(a + (b - a) * t * t) * 2.0 * (b - a) * t * h / 2.0;
            }
        }
    }
    sum
}

/// Gauss-Legendre nodes and weights on [-1, 1].
fn gauss_legendre(n: usize) -> Vec<(f64, f64)> {
    let nf = n as f64;
    (1..=n)
        .map(|i| {
            let mut x = fmath::cos(PI * (i as f64 - 0.25) / (nf + 0.5));
            let mut dp = 1.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let k = k as f64;
                    (p0, p1) = (p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k);
                }
                dp = nf * (x * p1 - p0) / (x * x - 1.0);
                let dx = p1 / dp;
                x -= dx;
                if dx.abs() < 1e-16 {
                    break;
                }
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// The pin test's figures agree with the independent quadrature.
#[test]
fn the_pin_test_s_figures_for_what_lies_past_the_sides_hold() {
    for (r, pin) in [(2.0, 0.019_653_711_339), (4.0, 4.564_410_213_605)] {
        let q = past_the_sides(r);
        assert!((q - pin).abs() < 1e-7, "r {r}: {q} vs the pin's {pin}");
    }
}

/// #28050: the boss's foot round past the block's rim builds, trimmed by the block's sides,
/// whichever way the boss's seam faces (its rail off the top there, or on it).
#[test]
fn a_boss_foot_round_past_the_blocks_rim_is_trimmed_by_its_sides() {
    let mut failed = Vec::new();
    for (r, seam) in [(2.0, 1.0), (4.0, 1.0), (2.0, -1.0), (4.0, -1.0)] {
        let b = boss_near_the_rim(seam);
        let base = vol(&b);
        assert!((base - (48_000.0 + PI * 2.5 * 2.5 * 10.0)).abs() < 1e-9 * base);
        let ring = 2.0
            * PI
            * (1.0 - PI / 4.0)
            * r
            * r
            * (2.5 + (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI)) * r);
        let want = base + ring - past_the_sides(r);
        let ask = BlendAsk {
            edges: vec![foot(&b)],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let got = match with_cx(|cx| blend(&b, &[ask], cx)) {
            Ok(d) => d.done.body,
            Err(e) => {
                failed.push(format!("r {r} seam {seam}: {e:?}"));
                continue;
            }
        };
        let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap().class);
        let v = vol(&got);
        if class != Class::Solid || (v - want).abs() >= 1e-6 {
            failed.push(format!("r {r} seam {seam}: {class:?}, {v} vs {want}"));
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// #645: the plate and post plus the complete foot ring (Pappus), less the part beyond
/// one or both plate sides at distance d. Integrate the height of the round times the arc beyond that side. With
/// rho = d + over * t² the arc starts smoothly at t = 0.
fn post_volume(over: f64, width: f64, sides: u32) -> f64 {
    let d = 6.0 - over;
    let past: f64 = gauss_legendre(32)
        .into_iter()
        .map(|(x, weight)| {
            let t = (x + 1.0) * 0.5;
            let rho = d + over * t * t;
            let height = 1.0 - (1.0 - (6.0 - rho) * (6.0 - rho)).sqrt();
            weight * height * 2.0 * rho * fmath::acos(d / rho) * over * t
        })
        .sum();
    let ring = 2.0 * PI * (5.0 * (1.0 - PI / 4.0) + 5.0 / 6.0 - PI / 4.0);
    200.0 * width + 200.0 * PI + ring - f64::from(sides) * past
}

const SEAMS: [i32; 6] = [0, 1, 37, 90, 179, 180];

fn seam(degrees: i32) -> Vec3 {
    match degrees {
        0 => Vec3::X,
        90 => Vec3::Y,
        180 => -Vec3::X,
        _ => {
            let a = f64::from(degrees).to_radians();
            Vec3::new(fmath::cos(a), fmath::sin(a), 0.0)
        }
    }
}

#[test]
fn a_post_foot_just_past_a_plate_side_is_cut_for_every_seam() {
    check_post(false);
}

#[test]
fn a_post_foot_just_past_two_opposite_sides_is_cut_for_every_seam() {
    check_post(true);
}

fn check_post(both: bool) {
    use crate::sc::{block, edge_at, round, sound, union};

    let mut failed = Vec::new();
    for over in [2e-5, 1e-4, 2e-4, 5e-4, 1e-3, 5e-3, 1e-2, 0.2, 0.5] {
        let d = 6.0 - over;
        let (width, sides) = if both { (2.0 * d, 2) } else { (20.0, 1) };
        let plate = block([-d, -10.0, -10.0], [width, 20.0, 10.0]);
        let want = post_volume(over, width, sides);
        for degrees in SEAMS {
            let case = format!("{sides} sides, over {over}, seam {degrees}");
            let frame = Frame::new(Point3::ORIGIN, Vec3::Z, seam(degrees)).unwrap();
            let post = with_cx(|cx| scx_make::cylinder(&frame, mm(5.0), mm(8.0), cx))
                .unwrap()
                .body;
            let b = union(&plate, &post);
            let foot = edge_at(&b, [5.0, 0.0, 0.0]);
            let got = match round(&b, &[foot], 1.0) {
                Ok(body) => body,
                Err(e) => {
                    failed.push(format!("{case}: {e:?}"));
                    continue;
                }
            };
            sound(&case, &got);
            assert_eq!(got.regions().filter(|r| r.is_solid()).count(), 1, "{case}");
            // With opposite cuts the footprint separates the plate top into two faces.
            assert_eq!(got.faces().count(), if both { 10 } else { 9 }, "{case}");
            let v = vol(&got);
            assert!((v - want).abs() < 1e-7, "{case}: {v} vs {want}");
            // At small overruns even the entire missing cap weighs less than the volume
            // tolerance. Check both ends of the cut on the plate's top edge as well.
            cut_ends(&got, -d, over, &case);
            if both {
                cut_ends(&got, d, over, &case);
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// How many edges say the order of the walls beside them was read by samples.
fn walls_owed(body: &Brep) -> usize {
    use scx_num::cert::Owed;

    body.edges()
        .filter(|e| {
            let basis = e.accuracy().map(|r| r.basis);
            basis.and_then(|b| b.owes()) == Some(Owed::WallsOrder)
        })
        .count()
}

/// The foot's ring, whose radius is `|x| + over`, ends on the plate's side at `x`.
fn cut_ends(body: &Brep, x: f64, over: f64, case: &str) {
    let y = (over * (2.0 * x.abs() + over)).sqrt();
    for end in [-y, y] {
        let p = Point3::new(x, end, 0.0);
        assert!(
            body.vertices().any(|v| (v.point() - p).length() < 1e-5),
            "{case}: missing cut at {p:?}"
        );
    }
}

/// Inspect the ring before the union can absorb a side face. The maximum height
/// 1 - sqrt(1 - e²) crosses the default zone between 0.0044 and 0.0046 mm.
/// The block cuts both sides at once, independently of the blend's construction.
#[test]
fn opposite_ring_cuts_change_from_edges_to_proved_faces_at_resolution() {
    use crate::sc::{block, p2, revolve_in, sound};
    use scx_planar::{Segment, Sense};
    use scx_surface::Surface;

    for degrees in SEAMS {
        let x = seam(degrees);
        let frame = Frame::new(Point3::ORIGIN, x.cross(Vec3::Z), x).unwrap();
        let (p, a, b) = (p2(5.0, 0.0), p2(6.0, 0.0), p2(5.0, 1.0));
        let ring = revolve_in(
            &frame,
            vec![
                Segment::line(p, a),
                Segment::arc(p2(6.0, 1.0), a, b, Sense::Reversed),
                Segment::line(b, p),
            ],
        );
        for (over, face) in [
            (0.0001, false),
            (0.0044, false),
            (0.0046, true),
            (0.005, true),
        ] {
            let d = 6.0 - over;
            let slab = block([-d, -10.0, -10.0], [2.0 * d, 20.0, 20.0]);
            let case = format!("ring, over {over}, seam {degrees}");
            let cut = with_cx(|cx| boolean(&ring, &slab, BooleanOp::Intersect, cx))
                .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                .body;
            sound(&case, &cut);
            for side in [-d, d] {
                cut_ends(&cut, side, over, &case);
                if !face {
                    // A seam can split the edge. Its pieces must span the whole chord
                    // and each be shared by the flat and the torus.
                    let length: f64 = cut
                        .edges()
                        .filter(|e| {
                            [e.start(), e.end()]
                                .iter()
                                .all(|v| (v.point().x - side).abs() < 1e-5)
                                && e.fins().any(|f| {
                                    matches!(cut.face(f.face).unwrap().surface(), Surface::Torus(_))
                                })
                                && e.fins().any(|f| {
                                    matches!(cut.face(f.face).unwrap().surface(), Surface::Plane(_))
                                })
                        })
                        .map(|e| (e.start().point().y - e.end().point().y).abs())
                        .sum();
                    let chord = 2.0 * (over * (12.0 - over)).sqrt();
                    assert!(
                        (length - chord).abs() < 1e-5,
                        "{case}: {side}, {length} vs {chord}"
                    );
                }
                let mut count = 0;
                for f in cut.faces() {
                    if let Surface::Plane(plane) = f.surface()
                        && plane.frame().z().dot(Vec3::X).abs() > 0.99
                        && (plane.frame().origin().x - side).abs() < 1e-5
                    {
                        assert_eq!(f.record().is_bounded_region(), Some(true), "{case}: {side}");
                        count += 1;
                    }
                }
                assert_eq!(count, usize::from(face), "{case}: side {side}");
            }
        }
    }
}

/// The same ring with one side cut away, as the common part with a block (in either order)
/// and as the ring less a block: one edge where the strip `1 - sqrt(1 - e^2)` is lower than
/// the resolution, a face where it is higher. A hundredth past the `e` where it is as high,
/// a seam inside the strip leaves one part of it lower than the resolution and one higher.
#[test]
fn a_ring_strip_is_one_edge_below_the_resolution_whichever_way_it_is_cut() {
    use crate::sc::{block, p2, revolve_in, sound};
    use scx_brep::op::Settings;
    use scx_num::cert::Proofs;
    use scx_planar::{Segment, Sense};

    let zone = Document::default().resolution().zone().mm();
    let limit = (zone * (2.0 - zone)).sqrt();
    let mut failed = Vec::new();
    for degrees in [0.0, 1.0, 37.0, 179.0, 179.6, 180.0] {
        let a = f64::to_radians(degrees);
        let x = Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
        let frame = Frame::new(Point3::ORIGIN, x.cross(Vec3::Z), x).unwrap();
        let (p, a, b) = (p2(5.0, 0.0), p2(6.0, 0.0), p2(5.0, 1.0));
        let ring = revolve_in(
            &frame,
            vec![
                Segment::line(p, a),
                Segment::arc(p2(6.0, 1.0), a, b, Sense::Reversed),
                Segment::line(b, p),
            ],
        );
        for ratio in [0.02, 0.5, 0.999, 1.01, 1.5] {
            let over = ratio * limit;
            let d = 6.0 - over;
            let near = block([-d, -10.0, -10.0], [20.0, 20.0, 20.0]);
            let past = block([-d - 20.0, -10.0, -10.0], [20.0, 20.0, 20.0]);
            // The strip's cap weighs less than 1e-9 here.
            let want = 2.0 * PI * (5.0 * (1.0 - PI / 4.0) + 5.0 / 6.0 - PI / 4.0);
            for (name, a, b, op) in [
                ("common", &ring, &near, BooleanOp::Intersect),
                ("common, block first", &near, &ring, BooleanOp::Intersect),
                ("less", &ring, &past, BooleanOp::Subtract),
            ] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let case = format!("{name}, {proofs:?}, {ratio} of the limit, seam {degrees}");
                    let doc = Document::default();
                    let settings = Settings::new().with_proofs(proofs);
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let mut cx =
                        Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
                    let cut = match boolean(a, b, op, &mut cx) {
                        Ok(done) => done.body,
                        Err(e) => {
                            failed.push(format!("{case}: {e:?}"));
                            continue;
                        }
                    };
                    sound(&case, &cut);
                    cut_ends(&cut, -d, over, &case);
                    assert!((vol(&cut) - want).abs() < 1e-7, "{case}");
                    if ratio < 1.0 {
                        assert_eq!(cut.faces().count(), 3, "{case}");
                    }
                    // A seam inside the strip leaves a part of it lower than the resolution.
                    // Sampling decides the whole as one edge, and the edge says so.
                    let whole = proofs == Proofs::Sample
                        && ratio == 1.01
                        && [179.0, 179.6].contains(&degrees);
                    assert_eq!(walls_owed(&cut), usize::from(whole), "{case}");
                    if whole {
                        assert_eq!(cut.faces().count(), 3, "{case}");
                    }
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// A strip a little higher than the resolution, the post's seam inside it: its part on
/// one side of the seam is lower. Proofs make that part one edge and leave the other its
/// face. Sampling reads the strip as one. It built the seams at 179.6 and 181 degrees before
/// there was a proof and has to still; it refuses the two others (`pcurve_off_surface`).
#[test]
fn a_foot_whose_strip_is_partly_lower_than_the_resolution_is_cut_in_both_modes() {
    use crate::sc::{block, edge_at, sound, union};
    use scx_brep::op::{NoTrace, Settings, WarningKind};
    use scx_num::cert::{Owed, Proofs};

    let zone = Document::default().resolution().zone().mm();
    let over = 1.01 * (zone * (2.0 - zone)).sqrt();
    let d = 6.0 - over;
    let plate = block([-d, -10.0, -10.0], [20.0, 20.0, 10.0]);
    let want = post_volume(over, 20.0, 1);
    for degrees in [179.0, 179.6, 180.4, 181.0] {
        let a = f64::to_radians(degrees);
        let x = Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
        let post = with_cx(|cx| scx_make::cylinder(&frame, mm(5.0), mm(8.0), cx))
            .unwrap()
            .body;
        let b = union(&plate, &post);
        let ask = BlendAsk {
            edges: vec![edge_at(&b, [5.0, 0.0, 0.0])],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        };
        for proofs in [Proofs::Prove, Proofs::Sample] {
            if proofs == Proofs::Sample && ![179.6, 181.0].contains(&degrees) {
                continue;
            }
            let case = format!("{proofs:?}, seam {degrees}");
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = blend(&b, std::slice::from_ref(&ask), &mut cx)
                .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                .done;
            let got = made.body;
            sound(&case, &got);
            assert_eq!(got.faces().count(), 9, "{case}");
            // The whole strip is read by samples. The edge goes with the ring's cut, its debt
            // stays in the report.
            let walls = made.report.warnings.iter().any(|w| {
                w.kind
                    == WarningKind::Decided {
                        owed: Owed::WallsOrder,
                    }
            });
            assert_eq!(walls, proofs == Proofs::Sample, "{case}: {:?}", made.report);
            assert!((vol(&got) - want).abs() < 1e-7, "{case}");
            cut_ends(&got, -d, over, &case);
        }
    }
}

/// The same strip at the foot of wider posts, whose round is a thinner tube. Sampling built these
/// seams before a thin tube's gap was read more narrowly and has to still, as the proofs do.
#[test]
fn the_foot_of_a_wide_post_over_such_a_strip_is_cut_in_both_modes() {
    use crate::sc::{block, edge_at, sound, union};
    use scx_brep::op::{NoTrace, Settings};
    use scx_num::cert::Proofs;

    let zone = Document::default().resolution().zone().mm();
    let over = 1.01 * (zone * (2.0 - zone)).sqrt();
    for (r, off) in [(32.0, 0.4), (125.0, 0.4)] {
        let ring = r + 1.0;
        let (d, side) = (ring - over, 2.0 * ring + 10.0);
        let plate = block([-d, -side, -10.0], [d + side, 2.0 * side, 10.0]);
        let a = f64::to_radians(180.0 - off * (6.0 / ring).sqrt());
        let x = Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
        let post = with_cx(|cx| scx_make::cylinder(&frame, mm(r), mm(8.0), cx))
            .unwrap()
            .body;
        let b = union(&plate, &post);
        let ask = BlendAsk {
            edges: vec![edge_at(&b, [r, 0.0, 0.0])],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        };
        // The part past the side weighs less than 1e-7 here.
        let round = 2.0 * PI * (r * (1.0 - PI / 4.0) + 5.0 / 6.0 - PI / 4.0);
        let want = (d + side) * 2.0 * side * 10.0 + PI * r * r * 8.0 + round;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let case = format!("post {r}, {proofs:?}");
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let got = blend(&b, std::slice::from_ref(&ask), &mut cx)
                .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                .done
                .body;
            sound(&case, &got);
            assert_eq!(got.faces().count(), 9, "{case}");
            assert!((vol(&got) - want).abs() < 1e-6, "{case}: {}", vol(&got));
            cut_ends(&got, -d, over, &case);
        }
    }
}
