// Written for solidcorex. Apache-2.0.
//! `offset_faces` with `Join::Round` (research 80 `OF4`, §6f) against closed forms. Every
//! result passes the check as `Class::Solid` and encodes to the same bytes on a second run.
//!
//! - **Steiner** (convex polytopes): the rounded offset by `d` is the Minkowski sum with a
//!   ball, of volume `V + A d + M d^2 + (4/3) pi d^3`, `A` the area and `M` the sum over the
//!   edges of length times exterior angle over 2.
//! - **Cylinder** (Pappus): the rim tube is a torus taking away, from the extended
//!   cylinder, the corner square less a quarter disc swept about the axis.
//! - **Erosion**: inward, a block is the smaller block with no rounding; an L prism keeps the
//!   extended join at its convex corners and gains back, at its reflex corner, the square
//!   less the quarter disc the extended join cut.
//! - **Subset** (§6f): with the ends not asked, an L prism grows by the 2D rounded offset of
//!   its section (§6f.2's concave truth); a block with its bottom not asked is the lower
//!   half of the rounded block twice as tall.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::expect_used
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId, Origin};
use scx_check::{Class, Finding, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, JoinWhy, Offset, OffsetError, OffsetUnsupported, offset_faces};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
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

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn round(b: &Brep, asks: &[(FaceId, f64)]) -> Result<Done<Offset>, OffsetError> {
    let asks: Vec<(FaceId, Length)> = asks.iter().map(|&(f, d)| (f, mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, Join::Round, cx))
}

/// Rounds, then holds the result to its volume, the check and a second run's bytes.
fn rounded(b: &Brep, asks: &[(FaceId, f64)], want: f64) -> Done<Offset> {
    let done = round(b, asks).unwrap();
    close(vol(&done.body), want);
    assert_eq!(class(&done.body), Class::Solid);
    let again = round(b, asks).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
    assert_eq!(done.report.work, again.report.work);
    done
}

fn all(faces: &[FaceId], d: f64) -> Vec<(FaceId, f64)> {
    faces.iter().map(|&f| (f, d)).collect()
}

fn count(b: &Brep, kind: fn(&Surface) -> bool) -> usize {
    b.faces().filter(|f| kind(f.surface())).count()
}

fn block(a: f64, b: f64, c: f64) -> scx_make::Made<scx_make::BlockFaces> {
    scx_make::block(
        &plain(),
        [mm(a), mm(b), mm(c)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
}

fn block_faces(m: &scx_make::Made<scx_make::BlockFaces>) -> Vec<FaceId> {
    let mut f = vec![m.faces.bottom, m.faces.top];
    f.extend(m.faces.sides);
    f
}

/// Steiner's volume of a block grown by a ball of radius `d`.
fn steiner_block(a: f64, b: f64, c: f64, d: f64) -> f64 {
    a * b * c
        + 2.0 * d * (a * b + b * c + c * a)
        + PI * d * d * (a + b + c)
        + 4.0 / 3.0 * PI * d * d * d
}

/// A prism over the closed polygon `pts`, `0 <= z <= h`, with its faces: start, end, walls.
fn prism(pts: &[[f64; 2]], h: f64) -> (Brep, Vec<FaceId>, Vec<FaceId>) {
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let made = scx_make::extrude(
        &region,
        &plain(),
        Span::new(mm(0.0), mm(h)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let ends = vec![made.faces.start, made.faces.end];
    let walls = made.faces.walls[0].clone();
    (made.body, ends, walls)
}

/// The L of 20 x 20 with a 10 x 10 notch: area 300, perimeter 80, five convex corners and
/// one reflex.
const ELL: [[f64; 2]; 6] = [
    [0.0, 0.0],
    [20.0, 0.0],
    [20.0, 10.0],
    [10.0, 10.0],
    [10.0, 20.0],
    [0.0, 20.0],
];

#[test]
fn a_block_rounds_outward_to_its_steiner_volume() {
    let (a, b, c) = (30.0, 20.0, 10.0);
    let m = block(a, b, c);
    let faces = block_faces(&m);
    for d in [1.0, 2.5, 4.0] {
        let done = rounded(&m.body, &all(&faces, d), steiner_block(a, b, c, d));
        let out = &done.body;
        // six slabs' faces, twelve tubes, eight balls
        assert_eq!(out.faces().len(), 26);
        assert_eq!(count(out, |s| matches!(s, Surface::Cylinder(_))), 12);
        assert_eq!(count(out, |s| matches!(s, Surface::Sphere(_))), 8);
        for f in out.faces() {
            match f.surface() {
                Surface::Cylinder(cy) => close(cy.radius().mm(), d),
                Surface::Sphere(sp) => {
                    close(sp.radius().mm(), d);
                    // each ball is centred on a corner of the old block
                    let o = sp.frame().origin();
                    for (x, size) in [(o.x, a), (o.y, b), (o.z, c)] {
                        assert!(x.abs() < 1e-9 || (x - size).abs() < 1e-9, "{o:?}");
                    }
                }
                _ => {}
            }
        }
        // Lineage across both steps: each tube is made along an edge of the old block.
        let old: Vec<_> = m.body.edges().map(scx_brep::Edge::id).collect();
        let tubes = done
            .changes
            .faces
            .created
            .iter()
            .filter(|(_, o)| {
                o.iter()
                    .any(|o| matches!(o, Origin::Edge(e) if old.contains(e)))
            })
            .count();
        assert_eq!(tubes, 12);
    }
}

#[test]
fn a_hexagonal_prism_rounds_to_its_steiner_volume() {
    // Side s, height h: walls meet at an exterior angle pi/3, the rims at pi/2, so
    // M = 6 h (pi/3) / 2 + 12 s (pi/2) / 2 = pi h + 3 pi s.
    let (s, h) = (6.0, 9.0);
    let y = s * 3f64.sqrt() / 2.0;
    let pts = [
        [s, 0.0],
        [s / 2.0, y],
        [-s / 2.0, y],
        [-s, 0.0],
        [-s / 2.0, -y],
        [s / 2.0, -y],
    ];
    let (body, ends, walls) = prism(&pts, h);
    let hex = 1.5 * 3f64.sqrt() * s * s;
    let (v, area, m) = (hex * h, 2.0 * hex + 6.0 * s * h, PI * h + 3.0 * PI * s);
    let mut faces = ends;
    faces.extend(walls);
    for d in [0.5, 2.0] {
        let want = v + area * d + m * d * d + 4.0 / 3.0 * PI * d * d * d;
        let done = rounded(&body, &all(&faces, d), want);
        assert_eq!(done.body.faces().len(), 8 + 18 + 12);
    }
}

#[test]
fn a_block_erodes_to_the_smaller_block() {
    let (a, b, c) = (30.0, 20.0, 10.0);
    let m = block(a, b, c);
    for d in [1.0, 2.5, 4.5] {
        let done = rounded(
            &m.body,
            &all(&block_faces(&m), -d),
            (a - 2.0 * d) * (b - 2.0 * d) * (c - 2.0 * d),
        );
        // erosion keeps a convex polytope's faces flat: no tube, no ball
        assert_eq!(done.body.faces().len(), 6);
        assert!(
            done.body
                .faces()
                .all(|f| matches!(f.surface(), Surface::Plane(_)))
        );
    }
    // past half the least width nothing is left, as with the extended join: no room behind the
    // faces (the pin's room test refuses the block at -6 `NoRoom`; `Collapses` until PF4533)
    assert!(matches!(
        round(&m.body, &all(&block_faces(&m), -6.0)),
        Err(OffsetError::NoRoom { .. })
    ));
}

/// The work it says is the least limit that makes it: which of its edges part is read from it too.
#[test]
fn a_block_on_its_bottom_rounds_on_the_work_it_says() {
    let m = block(30.0, 20.0, 10.0);
    let mut asks = vec![(m.faces.top, mm(1.0))];
    asks.extend(m.faces.sides.map(|f| (f, mm(1.0))));
    let doc = doc();
    let run = |grant: u64| {
        let mut own = PlainCx::with_budget(grant);
        let made = offset_faces(&m.body, &asks, Join::Round, &mut own.cx(&doc));
        // counted only: nothing is made of the report here
        made.map(|Done { body, report, .. }| (vol(&body).to_bits(), report.work))
            .map_err(|e| e.kind())
    };
    let (whole, work) = run(u64::MAX).unwrap();
    assert_eq!(run(work), Ok((whole, work)));
    assert_eq!(run(work - 1), Err(ErrorKind::Exhausted));
}

/// So it is with the last look at what was made, where no edge parts (a block or a cylinder made smaller) and where
/// tubes go on the edges that do (an L made larger).
#[test]
fn a_rounded_offset_goes_on_the_work_it_says() {
    let doc = doc();
    let m = block(30.0, 20.0, 10.0);
    let rod = scx_make::cylinder(&plain(), mm(5.0), mm(10.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    for (body, d) in [(m.body, -1.0), (rod, -1.0), (prism(&ELL, 8.0).0, 1.0)] {
        let asks: Vec<_> = body.faces().map(|f| (f.id(), mm(d))).collect();
        let run = |grant: u64| {
            let mut own = PlainCx::with_budget(grant);
            let made = offset_faces(&body, &asks, Join::Round, &mut own.cx(&doc));
            // counted only: nothing is made of the report here
            made.map(|Done { body, report, .. }| (vol(&body).to_bits(), report.work))
                .map_err(|e| e.kind())
        };
        let (whole, work) = run(u64::MAX).unwrap();
        assert_eq!(run(work), Ok((whole, work)));
        assert_eq!(run(work - 1), Err(ErrorKind::Exhausted));
    }
}

#[test]
fn a_cylinders_rim_rounds_to_a_torus() {
    let (r, h) = (5.0, 10.0);
    let m = scx_make::cylinder(&plain(), mm(r), mm(h), &mut PlainCx::new().cx(&doc())).unwrap();
    // The corner square less the quarter disc, swept about the axis (Pappus): its first
    // moment about the axis is (1 - pi/4) d^2 r + d^3 / 6.
    let rim = |d: f64| 2.0 * PI * ((1.0 - PI / 4.0) * d * d * r + d * d * d / 6.0);
    for d in [1.0, 3.0] {
        // The top and the wall: one tube at the top rim, the bottom extended.
        let done = rounded(
            &m.body,
            &[(m.faces.top, d), (m.faces.wall, d)],
            PI * (r + d) * (r + d) * (h + d) - rim(d),
        );
        assert_eq!(count(&done.body, |s| matches!(s, Surface::Torus(_))), 1);
        assert_eq!(done.body.faces().len(), 4);
        // Every face: both rims. Steiner's d^2 term here is pi^2 r from the rims plus the
        // wall's mean curvature over its area, pi h.
        let faces = [m.faces.bottom, m.faces.top, m.faces.wall];
        let want = PI * r * r * h
            + (2.0 * PI * r * r + 2.0 * PI * r * h) * d
            + (PI * PI * r + PI * h) * d * d
            + 4.0 / 3.0 * PI * d * d * d;
        let done = rounded(&m.body, &all(&faces, d), want);
        assert_eq!(count(&done.body, |s| matches!(s, Surface::Torus(_))), 2);
        for f in done.body.faces() {
            if let Surface::Torus(t) = f.surface() {
                close(t.minor().mm(), d);
                close(t.major().mm(), r);
            }
        }
    }
    // Inward the rims are convex, so the eroded cylinder is the smaller cylinder.
    let faces = [m.faces.bottom, m.faces.top, m.faces.wall];
    let done = rounded(&m.body, &all(&faces, -2.0), PI * 9.0 * 6.0);
    assert_eq!(done.body.faces().len(), 3);
}

#[test]
fn an_ell_prism_with_its_ends_not_asked_grows_by_its_rounded_section() {
    // §6f.2: L (A + P d + (5 pi / 4) d^2 - d^2): a quarter disc at each convex corner, the
    // strips overlapping in a d x d square at the reflex one.
    let (body, ends, walls) = prism(&ELL, 8.0);
    for d in [1.0, 2.5] {
        let area = 300.0 + 80.0 * d + (5.0 * PI / 4.0 - 1.0) * d * d;
        let done = rounded(&body, &all(&walls, d), 8.0 * area);
        // five tubes, no ball (the ends are not asked)
        assert_eq!(count(&done.body, |s| matches!(s, Surface::Cylinder(_))), 5);
        assert_eq!(done.body.faces().len(), 8 + 5);
        // the ends stay on their planes
        for &e in &ends {
            assert!(done.body.face(e).is_some());
        }
    }
}

#[test]
fn an_ell_prism_erodes_with_its_reflex_corner_rounded() {
    // Inward by t with the ends not asked: the extended join's A - P t + 4 t^2, and back at
    // the reflex corner the square less the quarter disc, (1 - pi/4) t^2.
    let (body, _ends, walls) = prism(&ELL, 8.0);
    for t in [1.0, 2.5] {
        let area = 300.0 - 80.0 * t + (5.0 - PI / 4.0) * t * t;
        let done = rounded(&body, &all(&walls, -t), 8.0 * area);
        assert_eq!(count(&done.body, |s| matches!(s, Surface::Cylinder(_))), 1);
    }
}

#[test]
fn a_block_with_its_bottom_not_asked_is_half_the_rounded_block_twice_as_tall() {
    let (a, b, c) = (30.0, 20.0, 10.0);
    let m = block(a, b, c);
    let mut asks = vec![m.faces.top];
    asks.extend(m.faces.sides);
    for d in [1.0, 3.0] {
        let done = rounded(
            &m.body,
            &all(&asks, d),
            steiner_block(a, b, 2.0 * c, d) / 2.0,
        );
        // eight tubes, four balls at the top corners
        assert_eq!(count(&done.body, |s| matches!(s, Surface::Cylinder(_))), 8);
        assert_eq!(count(&done.body, |s| matches!(s, Surface::Sphere(_))), 4);
    }
}

#[test]
fn unequal_distances_across_a_parting_edge_are_typed() {
    let m = block(10.0, 10.0, 10.0);
    let got = round(&m.body, &[(m.faces.top, 1.0), (m.faces.sides[0], 2.0)]);
    let Err(OffsetError::Unsupported(OffsetUnsupported::Join {
        edge: Some(e),
        why: JoinWhy::Unequal,
    })) = got
    else {
        panic!("not unequal: {:?}", got.map(|d| d.report.work));
    };
    let faces: Vec<FaceId> = m.body.edge(e).unwrap().fins().map(|f| f.face).collect();
    assert!(faces.contains(&m.faces.top) && faces.contains(&m.faces.sides[0]));
    // Unequal but overlapping (a convex edge inward): the extended join, built.
    let mut asks = all(&block_faces(&m), -1.0);
    asks[1].1 = -2.0;
    rounded(&m.body, &asks, 8.0 * 8.0 * 7.0);
    let named = OffsetError::Unsupported(OffsetUnsupported::Join {
        edge: Some(e),
        why: JoinWhy::Unequal,
    });
    assert_eq!(named.name(), "offset_unsupported_join");
}

/// The L prism of [`ELL`], `h` high, grown by a ball of radius `d`, by hand (research 74
/// §87): the L is the union of the boxes `A = 20 x 10` and `C = 10 x 20` (each `h` high), which
/// overlap in `D = 10 x 10`, so the grown L is `A+ ∪ C+`, of volume `|A+| + |C+| - |A+ ∩ C+|`.
/// `A+ ∩ C+` is `D+` and, at the reflex edge, the points within `d` of both `A` and `C` but
/// not of `D`: along the edge the square `d x d` less its quarter disc, and past each end, at
/// height `c` above it, the same with `d^2 - c^2` for `d^2`, `∫₀^d (d² - c²) dc = 2 d³ / 3`
/// per end (the Steinmetz corner where the rim tubes cross).
fn grown_ell(h: f64, d: f64) -> f64 {
    let notch = (1.0 - PI / 4.0) * (h * d * d + 2.0 * (2.0 / 3.0) * d * d * d);
    2.0 * steiner_block(20.0, 10.0, h, d) - steiner_block(10.0, 10.0, h, d) - notch
}

#[test]
fn an_ell_prism_rounded_by_one_then_two_is_rounded_by_three() {
    // Research 74 §87: the L rounded by 1 has two concave creases where its rim tubes cross (each a
    // Steinmetz ellipse, the tubes tangent where they leave the cap). Read at that end alone
    // the crease is tangent, at its middle concave; along all of it, concave, proved. So
    // the second offset adds no tube there and builds: the Minkowski sums add.
    let (body, ends, walls) = prism(&ELL, 10.0);
    let mut faces = ends.clone();
    faces.extend(&walls);
    let once = rounded(&body, &all(&faces, 1.0), grown_ell(10.0, 1.0));
    let ids: Vec<FaceId> = once.body.faces().map(scx_brep::Face::id).collect();
    let mut creases = 0;
    for e in once.body.edges() {
        let (id, ends) = (e.id(), e.ends());
        let mut budget = Budget::unlimited();
        let along =
            scx_bodyq::convex_along(&once.body, id, 1e-4, &mut budget, &Stop::new()).unwrap();
        let at = ends.map(|v| scx_bodyq::convex_at(&once.body, id, v, 1e-4).unwrap());
        if at.contains(&scx_bodyq::Convexity::Tangent)
            && at.contains(&scx_bodyq::Convexity::Concave)
        {
            assert_eq!(along, scx_bodyq::ConvexAlong::Concave, "{id:?}");
            creases += 1;
        } else {
            // every other edge is a line or circle its faces are symmetric about: decided by
            // form, one reading
            assert_eq!(budget.used(), 1, "{id:?}");
        }
    }
    assert_eq!(creases, 2);
    let twice = rounded(&once.body, &all(&ids, 2.0), grown_ell(10.0, 3.0));
    let thrice = rounded(&body, &all(&faces, 3.0), grown_ell(10.0, 3.0));
    assert_eq!(twice.body.faces().len(), thrice.body.faces().len());
    assert_eq!(twice.body.edges().len(), thrice.body.edges().len());
}

/// The pin's #13685 washer: revolved about the frame's y axis from (2, -1), (4, -1), (4, 1),
/// (2, 1), (1, 0) (radius, height), a convex section. Its hole is two cones meeting at an
/// inner ridge, a circle of radius 1 at height 0, whose tube folds past an outset of 1.
fn washer() -> Brep {
    revolved(&WASHER)
}

/// The solid revolved a whole turn about the frame's y axis from the section `pts`
/// (radius, height).
fn revolved(pts: &[[f64; 2]]) -> Brep {
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    scx_make::revolve(
        &region,
        &plain(),
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The washer's section, (radius, height), anticlockwise and convex.
const WASHER: [[f64; 2]; 5] = [[2.0, -1.0], [4.0, -1.0], [4.0, 1.0], [2.0, 1.0], [1.0, 0.0]];

/// The exact volume of the washer outset whole by `d`, for `d` below `sqrt(2)`. The points
/// within `d` of a solid of revolution are, in each half-plane through the axis, the points
/// within `d` of the section or of its mirror across the axis. The section is convex, so its
/// 2-D dilation is the section, a `len x d` rectangle out of each edge and a sector of
/// radius `d` at each vertex between its edges' normals. Below `sqrt(2)` only the ridge's
/// sector (centre (1, 0), normals at 135 and 225 degrees) crosses the axis, and the mirror
/// of the part across lies inside that sector, so the solid is the dilation clipped at the
/// axis. Pappus: 2 pi times its moment about the axis, the crossing segment's moment
/// `d^2 acos(1 / d) - s - 2 s^3 / 3` (`s = sqrt(d^2 - 1)`, negative) taken back out.
fn washer_outset(d: f64) -> f64 {
    let n = WASHER.len();
    let p = |i: usize| WASHER[i % n];
    let normal = |a: [f64; 2], b: [f64; 2]| {
        let l = fmath::hypot(b[0] - a[0], b[1] - a[1]);
        ([(b[1] - a[1]) / l, (a[0] - b[0]) / l], l)
    };
    let mut m = 0.0;
    for i in 0..n {
        let (a, b, c) = (p(i), p(i + 1), p(i + 2));
        // The section's own moment, by triangles from the origin.
        m += (a[0] + b[0]) * (a[0] * b[1] - b[0] * a[1]) / 6.0;
        // The edge's rectangle, its centroid half `d` out along the normal.
        let (u, l) = normal(a, b);
        m += l * d * (0.5 * (a[0] + b[0]) + 0.5 * d * u[0]);
        // The sector at `b`, from this edge's normal to the next's.
        let (v, _) = normal(b, c);
        let (t0, t1) = (fmath::atan2(u[1], u[0]), fmath::atan2(v[1], v[0]));
        let turn = (t1 - t0).rem_euclid(2.0 * PI);
        m += 0.5 * d * d * b[0] * turn + d * d * d / 3.0 * (fmath::sin(t0 + turn) - fmath::sin(t0));
    }
    if d > 1.0 {
        let s = (d * d - 1.0).sqrt();
        m -= d * d * fmath::acos(1.0 / d) - s - 2.0 * s * s * s / 3.0;
    }
    2.0 * PI * m
}

/// The washer outset whole past its ridge's radius is the solid within the distance of it,
/// the hole closed about the ridge, where the pin refuses the ridge's tube (#13685's
/// `TubeFolds`); short of the ridge, at 0.75, likewise. Held to the exact volume
/// (`washer_outset`).
#[test]
fn a_washer_outset_past_its_ridges_radius_closes_its_hole() {
    let w = washer();
    let faces: Vec<FaceId> = w.faces().map(scx_brep::Face::id).collect();
    for d in [0.75, 1.1, 1.25, 1.3] {
        // Past the ridge's radius the outset's outer tube is a spindle torus's outer arc
        // revolved, a procedural revolution, which has its own record (row `PF1086`): the
        // body writes, a second run gives the same bytes, and it reads back to them.
        let done = rounded(&w, &all(&faces, d), washer_outset(d));
        let bytes = scx_record::encode(&done.body).unwrap();
        let back = scx_record::decode(&bytes, &doc(), scx_record::Limits::default()).unwrap();
        assert_eq!(scx_record::encode(&back).unwrap(), bytes, "outset by {d}");
    }
}

/// At the ridge's radius, within a part in 1e12 either side, the hole closes to a point:
/// the outset is the solid within the distance, its two sides touching at one vertex on
/// the axis (the check's `VertexNotManifold`, two pieces, a solid still). The true shape,
/// held for review rather than a refusal.
#[test]
fn at_the_ridges_radius_the_washer_outset_touches_itself_on_the_axis() {
    let w = washer();
    let faces: Vec<FaceId> = w.faces().map(scx_brep::Face::id).collect();
    for d in [1.0 - 1e-12, 1.0 + 1e-12] {
        let done = round(&w, &all(&faces, d)).unwrap();
        let f = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Import).unwrap());
        assert_eq!(f.class, Class::Solid, "outset by {d}");
        let [Finding::VertexNotManifold { vertex, pieces: 2 }] = f.list[..] else {
            panic!("outset by {d}: {:?}", f.list);
        };
        let at = done.body.vertex(vertex).unwrap().point();
        assert!(at.distance(Point3::ORIGIN) < 1e-9, "outset by {d}: {at:?}");
        close(vol(&done.body), washer_outset(d));
    }
}

/// A solid cylinder of radius 1 and height 1 outset by 3: its rims' tubes face away from
/// the axis and never fold (the pin's #13685 `a_tube_facing_away_from_its_edges_centre_never_folds`).
/// Truth by Pappus: the section's dilation, clipped at the axis, has moment `29 + 9 pi / 2`
/// about it (the two end slabs, the outer slab and two quarter discs of radius 3).
#[test]
fn a_cylinders_rim_tubes_facing_away_from_the_axis_never_fold() {
    let c = revolved(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]);
    let faces: Vec<FaceId> = c.faces().map(scx_brep::Face::id).collect();
    rounded(&c, &all(&faces, 3.0), 2.0 * PI * (29.0 + 4.5 * PI));
}
