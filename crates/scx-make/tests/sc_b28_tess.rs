// Written for solidcorex. Apache-2.0.
//! SolidCraft's mesh tests on made bodies (batch B28 of row PF3018): sheets, extrusions,
//! revolves and lofts, restated on scx's makers and [`plan`]. Each test names the SolidCraft
//! test it carries in its doc comment, with its path at SolidCraft's `origin/main`
//! (`crates/kernel-solidcore/src/...`). SolidCraft's `Body::mesh(&MeshTolerance)` is [`plan`]
//! under [`spec_for`]. The truths are closed forms, the Full check and a closed mesh.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI};
use scx_num::fmath;
use std::collections::HashMap;

use scx_boolean::BooleanOp;
use scx_brep::Brep;
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_make::{Span, Turn};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_tess::{Mesh, MeshTolerance, PlanStats, TessSpec, plan, spec_for};

use crate::sc_b13::{block, body, clean, frame, mm, op, p2, region, volume, with_cx};

/// [`plan`] of `body` under `spec`, with nothing left out.
fn mesh_with(b: &Brep, spec: &TessSpec) -> (Mesh, PlanStats) {
    let (m, stats) = plan(b, spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(stats.unmeshed.is_empty(), "{:?}", stats.unmeshed);
    (m, stats)
}

fn mesh(b: &Brep, tolerance: &MeshTolerance) -> Mesh {
    mesh_with(b, &spec_for(tolerance, b).unwrap()).0
}

fn chord(c: f64) -> TessSpec {
    TessSpec::new(mm(c), Resolution::DEFAULT).unwrap()
}

/// Triangle sides with no side running the other way between the same two points, the points
/// within `q` taken as one: 0 for a closed mesh.
fn open_sides(m: &Mesh, q: f64) -> usize {
    let key = |i: u32| {
        let p = m.positions[i as usize];
        [p.x, p.y, p.z].map(|c| (c / q).round() as i64)
    };
    let mut sides: HashMap<([i64; 3], [i64; 3]), u32> = HashMap::new();
    for t in &m.triangles {
        for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            *sides.entry((key(a), key(b))).or_default() += 1;
        }
    }
    sides
        .keys()
        .filter(|(a, b)| !sides.contains_key(&(*b, *a)))
        .count()
}

fn corners(m: &Mesh, t: &[u32; 3]) -> [Point3; 3] {
    t.map(|i| m.positions[i as usize])
}

fn tri_area(m: &Mesh, t: &[u32; 3]) -> f64 {
    let [a, b, c] = corners(m, t);
    (b - a).cross(c - a).length() / 2.0
}

/// The volume and the area the triangles enclose.
fn measure(m: &Mesh) -> (f64, f64) {
    m.triangles.iter().fold((0.0, 0.0), |(v, s), t| {
        let [a, b, c] = corners(m, t).map(|q| q - Point3::ORIGIN);
        (v + a.dot(b.cross(c)) / 6.0, s + tri_area(m, t))
    })
}

fn sheet(r: &Region) -> Brep {
    body(
        with_cx(|cx| scx_make::sheet(core::slice::from_ref(r), &crate::sc_b13::xy(), cx)),
        "sheet",
    )
}

/// The area of the sheet's triangles.
fn mesh_area(m: &Mesh) -> f64 {
    m.triangles.iter().map(|t| tri_area(m, t)).sum()
}

/// SolidCraft's `a_face_bounded_by_two_short_arcs_keeps_an_area_to_mesh`
/// (`crates/kernel-solidcore/src/display_plan_tests.rs`): a lens on z = 0 between two radius
/// 1000 circles crossing at (±10, 0), meshed at a 0.5 mm chord: each arc sags 0.05 off its
/// chord, so a lone segment each would bound no area. A square 2000 wide stands 3000 away on
/// the same plane, so the body is far larger than the lens. SolidCraft halves each arc once and
/// asks the area of the rhombus that gives; how often an arc is cut is each mesher's own, but a
/// cut arc bounds no less than its middle does, so the lens's triangles cover at least the
/// rhombus and at most the lens (they lie inside its convex boundary), every point in the lens.
#[test]
fn a_face_bounded_by_two_short_arcs_keeps_an_area_to_mesh() {
    let (r, half) = (1000.0f64, 10.0f64);
    let c = (r * r - half * half).sqrt();
    let lens = region(
        vec![
            Segment::arc(p2(0.0, -c), p2(half, 0.0), p2(-half, 0.0), Sense::Forward),
            Segment::arc(p2(0.0, c), p2(-half, 0.0), p2(half, 0.0), Sense::Forward),
        ],
        vec![],
    );
    let far = region(
        (0..4)
            .map(|k| {
                let c = [
                    [3000.0, 0.0],
                    [5000.0, 0.0],
                    [5000.0, 2000.0],
                    [3000.0, 2000.0],
                ];
                let (a, b): ([f64; 2], [f64; 2]) = (c[k], c[(k + 1) % 4]);
                Segment::line(p2(a[0], a[1]), p2(b[0], b[1]))
            })
            .collect(),
        vec![],
    );
    let b = body(
        with_cx(|cx| scx_make::sheet(&[lens, far], &crate::sc_b13::xy(), cx)),
        "the lens and the square",
    );
    let (m, _) = mesh_with(&b, &chord(0.5));
    let of_lens = |t: &&[u32; 3]| corners(&m, t).iter().all(|q| q.x < 1000.0);
    let theta = fmath::asin(half / r);
    let exact = 2.0 * (r * r * theta - half * c);
    let rhombus = 2.0 * half * (r - c);
    let area: f64 = m
        .triangles
        .iter()
        .filter(of_lens)
        .map(|t| tri_area(&m, t))
        .sum();
    assert!(
        area >= rhombus * (1.0 - 1e-9) && area <= exact * (1.0 + 1e-9),
        "{area} vs {rhombus} to {exact}"
    );
    for q in m.positions.iter().filter(|q| q.x < 1000.0) {
        assert!(q.z.abs() < 1e-12);
        let inside = |cy: f64| fmath::hypot(q.x, q.y - cy) <= r * (1.0 + 1e-12);
        assert!(inside(-c) && inside(c), "{q:?}");
    }
}

/// SolidCraft's `a_face_touching_its_own_edge_meshes`
/// (`crates/kernel-solidcore/src/thin_face_tests.rs`, SolidCraft #1648): a face in the XY plane
/// between y = 0 and a quadratic arch from (5, h) to (0, h) whose middle dips 2.8e-7 below
/// y = 0, as the intersection curve does in that issue's union. SolidCraft assembles that face
/// from a record at a 1e-7 tolerance; its loop crosses itself, and scx refuses it as a region
/// by name (the arch touching the bottom side). The face with the arch's middle 1e-4 above y = 0 (ten times the resolution, a neck far thinner than any chord) is a region: at
/// chords 0.3, 0.08, 0.02 and 0.005 its triangles cover the face's boundary polygon (its
/// edges' polylines round its loop), the parts on both sides of the neck, and
/// their area is the face's within the chord over its width.
#[test]
fn a_face_touching_its_own_edge_meshes() {
    let h = 0.3175;
    let line = |a: (f64, f64), b: (f64, f64)| Segment::line(p2(a.0, a.1), p2(b.0, b.1));
    // The quadratic (5, h), (2.5, 2 lift - h), (0, h), its middle at `lift`, raised exactly
    // to a cubic.
    let outline = |lift: f64| {
        let (q0, q1, q2) = (p2(5.0, h), p2(2.5, 2.0 * lift - h), p2(0.0, h));
        vec![
            line((0.0, 0.0), (5.0, 0.0)),
            line((5.0, 0.0), (5.0, h)),
            Segment::Cubic {
                start: q0,
                c1: q0 + (q1 - q0) * (2.0 / 3.0),
                c2: q2 + (q1 - q2) * (2.0 / 3.0),
                end: q2,
            },
            line((0.0, h), (0.0, 0.0)),
        ]
    };
    let crossing = Region::new(outline(-2.8e-7), vec![], Resolution::DEFAULT);
    assert!(
        matches!(crossing, Err(scx_planar::PlanarError::Touching { .. })),
        "{crossing:?}"
    );
    let face = region(outline(1e-4), vec![]);
    let b = sheet(&face);
    for c in [0.3, 0.08, 0.02, 0.005] {
        let (m, _) = mesh_with(&b, &chord(c));
        // The boundary polygon: the shoelace area of the mesh's boundary sides (each a side of
        // one triangle only), which is the edges' polylines round the loop.
        let mut sides: HashMap<(u32, u32), u32> = HashMap::new();
        for t in &m.triangles {
            for (a, z) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
                *sides.entry((a, z)).or_default() += 1;
            }
        }
        let polygon: f64 = sides
            .keys()
            .filter(|(a, z)| !sides.contains_key(&(*z, *a)))
            .map(|&(a, z)| {
                let (p, q) = (m.positions[a as usize], m.positions[z as usize]);
                p.x * q.y - q.x * p.y
            })
            .sum::<f64>()
            / 2.0;
        let area = mesh_area(&m);
        assert!(
            (area - polygon.abs()).abs() < 1e-5,
            "at {c}: triangles cover {area}, the boundary {polygon}"
        );
        // The face's own area: the quadratic's mean height (h + 2 lift) / 3 over its width 5;
        // the arch's polyline is within the chord of it over that width.
        let exact = 5.0 * (h + 2.0 * 1e-4) / 3.0;
        assert!((area - exact).abs() <= 5.0 * c, "at {c}: {area} vs {exact}");
    }
}

/// SolidCraft's `a_drill_point_apex_leaves_no_zero_area_triangles`
/// (`crates/kernel-solidcore/src/display_plan_tests.rs`): blind holes, a box cut by a revolved
/// drill with a 118 degree point (radius 3.4 depth 8 in a 40 x 30 x 15 box, radius 3 depth 10
/// in a 60 x 40 x 15 one). At a 0.02 chord the mesh is closed, has no zero-area triangle at the
/// point's apex, and encloses the box less the bore and its cone to within its area times the
/// chord.
#[test]
fn a_drill_point_apex_leaves_no_zero_area_triangles() {
    for (size, at, r, depth) in [
        ([40.0, 30.0, 15.0], [20.0, 15.0, 15.0], 3.4, 8.0),
        ([60.0, 40.0, 15.0], [50.0, 20.0, 15.0], 3.0, 10.0),
    ] {
        let name = format!("hole r {r} depth {depth}");
        let bx = block([0.0; 3], size);
        let tip = r / fmath::tan(59f64.to_radians());
        let profile = region(
            crate::sc_b13::poly(&[[0.0, 0.6], [r, 0.6], [r, -depth], [0.0, -depth - tip]]),
            vec![],
        );
        // Region x the radius along +X, y the height along +Z, turned about the hole's axis.
        let meridian = frame(at, [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let drill = body(
            with_cx(|cx| scx_make::revolve(&profile, &meridian, Turn::Full, cx)),
            "drill",
        );
        let holed = op(&bx, &drill, BooleanOp::Subtract);
        clean(&holed, &name);
        let c = 0.02;
        let (m, _) = mesh_with(&holed, &chord(c));
        assert_eq!(open_sides(&m, 1e-7), 0, "{name}");
        for t in &m.triangles {
            let [a, b, q] = corners(&m, t);
            assert!(
                (b - a).cross(q - a).length() > 1e-12,
                "{name}: zero-area triangle {a:?} {b:?} {q:?}"
            );
        }
        let exact = size.iter().product::<f64>() - PI * r * r * (depth + tip / 3.0);
        let (v, area) = measure(&m);
        assert!((v - exact).abs() <= area * c, "{name}: {v} vs {exact}");
        assert!((volume(&holed) - exact).abs() < 1e-9 * exact, "{name}");
    }
}

/// The area inside a loop of cubic Béziers, `∮ x dy` by three-point Gauss–Legendre on each
/// (exact: `x y'` is of degree five).
fn cubic_loop_area(cubics: &[[Point2; 4]]) -> f64 {
    let gauss = [
        (0.5 - 0.5 * (0.6f64).sqrt(), 5.0 / 18.0),
        (0.5, 8.0 / 18.0),
        (0.5 + 0.5 * (0.6f64).sqrt(), 5.0 / 18.0),
    ];
    cubics
        .iter()
        .map(|[p0, p1, p2, p3]| {
            gauss
                .iter()
                .map(|&(t, w)| {
                    let s = 1.0 - t;
                    let x = s * s * s * p0.x
                        + 3.0 * s * s * t * p1.x
                        + 3.0 * s * t * t * p2.x
                        + t * t * t * p3.x;
                    let dy = 3.0 * s * s * (p1.y - p0.y)
                        + 6.0 * s * t * (p2.y - p1.y)
                        + 3.0 * t * t * (p3.y - p2.y);
                    w * x * dy
                })
                .sum::<f64>()
        })
        .sum()
}

/// A named loop: its cubics, then the points the straight way back passes.
type CollapsedLoop = (&'static str, Vec<[Point2; 4]>, Vec<Point2>);

/// Loops of cubic Béziers with handles collapsed on an end point (PF3223, SolidCraft #26442): a
/// letter's bowl, two cubics meeting at (10, 10) with the handle on that point collapsed on both
/// sides (zero speed there), closed by a line, once meeting at a corner and once smoothly; a
/// single cubic with its end handle collapsed, one with its start handle, one with both (a
/// straight cubic). Each is the cubics (the true tangent at a collapsed end is the next
/// non-zero leg) and then the straight way back through `closing`.
fn collapsed_handle_loops() -> Vec<CollapsedLoop> {
    let (a, tip, z) = (p2(0.0, 0.0), p2(10.0, 10.0), p2(0.0, 20.0));
    let top = p2(8.0, 18.0);
    vec![
        (
            "corner",
            vec![[a, p2(6.0, 0.0), tip, tip], [tip, tip, p2(6.0, 20.0), z]],
            vec![],
        ),
        (
            "smooth",
            vec![[a, p2(10.0, 0.0), tip, tip], [tip, tip, p2(10.0, 20.0), z]],
            vec![],
        ),
        (
            "end",
            vec![[a, p2(12.0, 2.0), top, top]],
            vec![p2(-5.0, 18.0)],
        ),
        (
            "start",
            vec![[a, a, p2(12.0, 18.0), top]],
            vec![p2(-5.0, 18.0)],
        ),
        ("both", vec![[a, a, top, top]], vec![p2(-5.0, 18.0)]),
    ]
}

/// The loop `cubics` then `closing` extruded 3, with the area it has by Green's theorem.
fn extruded_collapsed_loop(name: &str, cubics: &[[Point2; 4]], closing: &[Point2]) -> (Brep, f64) {
    let mut outline: Vec<Segment> = cubics
        .iter()
        .map(|&[start, c1, c2, end]| Segment::Cubic { start, c1, c2, end })
        .collect();
    let mut at = cubics.last().map_or_else(|| p2(0.0, 0.0), |c| c[3]);
    let start = cubics.first().map_or(at, |c| c[0]);
    let mut lines = Vec::new();
    for to in closing.iter().copied().chain([start]) {
        if to != at {
            outline.push(Segment::line(at, to));
            lines.push([at, at, to, to]);
        }
        at = to;
    }
    let area = cubic_loop_area(&[cubics, lines.as_slice()].concat());
    assert!(area > 50.0, "{name}: {area}");
    let b = body(
        with_cx(|cx| {
            scx_make::extrude(
                &region(outline, vec![]),
                &crate::sc_b13::xy(),
                Span::new(mm(0.0), mm(3.0)),
                cx,
            )
        }),
        name,
    );
    (b, area)
}

/// PF3223: a cubic whose handle is collapsed on an end point is a region, and extrudes to one
/// solid of the loop's area times 3 (SolidCraft's
/// `a_glyph_whose_cubics_have_collapsed_handles_extrudes`, `crates/kernel-solidcore/src/prism.rs`).
#[test]
fn cubics_with_collapsed_handles_extrude_to_a_solid_of_the_loops_volume() {
    for (name, cubics, closing) in collapsed_handle_loops() {
        let (b, area) = extruded_collapsed_loop(name, &cubics, &closing);
        let r = with_cx(|cx| scx_check::check(&b, cx, scx_check::Scope::Full)).unwrap();
        assert_eq!(r.class, scx_check::Class::Solid, "{name}: {r:?}");
        let v = volume(&b);
        assert!(
            (v - 3.0 * area.abs()).abs() < 1e-6 * area.abs(),
            "{name}: {v} for {area} mm² extruded 3 mm"
        );
    }
}

/// The same bodies pass the Full check with nothing found and nothing undecided (SolidCraft's
/// test asks the pin's full check): a collapsed handle's zero-speed end on an edge that
/// bounds the cap's plane is a letter's outline, not a kink (solidcore after
/// tangency-labs/solidcraft#26442, `scx_curve::EndSupport::BoundsPlane`); the walls' stalled
/// side is read by its exact limit normal (`scx_surface::Stall`), the zero-speed edges at
/// the tip vertex by their second derivative (`scx_curve::Curve::stops_at`), and where both
/// walls stall along the tip edge (`corner`, `smooth`) the band along it by the walls' second
/// partial across (`scx_check` band module doc, "Stalled sides"; PF3223).
#[test]
fn the_collapsed_handle_bodies_check_clean() {
    let mut left = Vec::new();
    for (name, cubics, closing) in collapsed_handle_loops() {
        let (b, _) = extruded_collapsed_loop(name, &cubics, &closing);
        let r = with_cx(|cx| scx_check::check(&b, cx, scx_check::Scope::Full)).unwrap();
        if r.class != scx_check::Class::Solid || !r.list.is_empty() || !r.undecided.is_empty() {
            left.push(format!(
                "{name}: {:?} {:?} {:?}",
                r.class, r.list, r.undecided
            ));
        }
    }
    assert!(left.is_empty(), "{left:#?}");
}

/// Row `PF3293`: the `corner` bowl with both tip handles moved 1e-6 along their legs, so no
/// end stalls. Its four tip-side edges' radius falls to 3.0e-5 mm just before the tip, below
/// test 14's 1.4e-3 (as the pin's check reads it, `CurveCusp`): the Full check names those
/// four `CurveShape { test: Radius }` and nothing else, where it ran for over ten minutes
/// before (the radius search split to the float beside the near-stalled end).
#[test]
fn a_bowl_whose_tip_handles_stop_just_short_names_the_tight_radius() {
    let (a, tip, z) = (p2(0.0, 0.0), p2(10.0, 10.0), p2(0.0, 20.0));
    let (c1, c2) = (p2(6.0, 0.0), p2(6.0, 20.0));
    let d = 1e-6;
    let toward = |from: Point2, to: Point2| {
        let (x, y) = (to.x - from.x, to.y - from.y);
        let l = (x * x + y * y).sqrt();
        p2(tip.x + d * x / l, tip.y + d * y / l)
    };
    let cubics = [[a, c1, toward(tip, c1), tip], [tip, toward(tip, c2), c2, z]];
    let (b, _) = extruded_collapsed_loop("near-stall corner", &cubics, &[]);
    let r = with_cx(|cx| scx_check::check(&b, cx, scx_check::Scope::Full)).unwrap();
    assert!(r.undecided.is_empty(), "{:?}", r.undecided);
    assert_eq!(r.list.len(), 4, "{:?}", r.list);
    assert!(
        r.list.iter().all(|f| matches!(
            f,
            scx_check::Finding::CurveShape {
                test: scx_curve::ShapeTest::Radius,
                ..
            }
        )),
        "{:?}",
        r.list
    );
}

/// The counter-clockwise rounded rectangle `w` by `h` with corner radius `r`, centred on the
/// origin.
fn rounded(w: f64, h: f64, r: f64) -> Vec<Segment> {
    let (x, y) = (w / 2.0, h / 2.0);
    let arc = |cx: f64, cy: f64, start: f64| {
        let at = |a: f64| p2(cx + r * fmath::cos(a), cy + r * fmath::sin(a));
        Segment::arc(p2(cx, cy), at(start), at(start + FRAC_PI_2), Sense::Forward)
    };
    vec![
        arc(x - r, -y + r, -FRAC_PI_2),
        Segment::line(p2(x, -y + r), p2(x, y - r)),
        arc(x - r, y - r, 0.0),
        Segment::line(p2(x - r, y), p2(-x + r, y)),
        arc(-x + r, y - r, FRAC_PI_2),
        Segment::line(p2(-x, y - r), p2(-x, -y + r)),
        arc(-x + r, -y + r, PI),
        Segment::line(p2(-x + r, -y), p2(x - r, -y)),
    ]
}

/// SolidCraft's `tube`: the down tube of a bicycle frame, rounded-rectangle sections (their x
/// along world Y) lofted along a bend.
fn tube() -> Brep {
    let s = |o: [f64; 3], y: [f64; 3], w: f64, h: f64, r: f64| {
        let y = Vec3::from(y);
        let z = Vec3::new(0.0, 1.0, 0.0).cross(y);
        Section::new(frame(o, [z.x, z.y, z.z], [0.0, 1.0, 0.0]), rounded(w, h, r))
    };
    let sections = [
        s([8.0, 0.0, 3.0], [-0.178, 0.0, 0.984], 38.0, 36.0, 10.8),
        s([80.0, 0.0, 16.0], [-0.211, 0.0, 0.977], 60.0, 52.0, 15.6),
        s([175.0, 0.0, 40.0], [-0.596, 0.0, 0.803], 76.0, 66.0, 19.8),
        s(
            [314.248, 0.0, 271.657],
            [-0.857, 0.0, 0.515],
            74.0,
            66.0,
            19.8,
        ),
        s(
            [422.553, 0.0, 451.835],
            [-0.857, 0.0, 0.515],
            66.0,
            60.0,
            18.0,
        ),
        s(
            [484.441, 0.0, 554.793],
            [-0.857, 0.0, 0.515],
            46.0,
            44.0,
            13.2,
        ),
    ];
    body(
        with_cx(|cx| loft(&sections, &Loft::new(LoftRules::as_saved()), cx)),
        "tube",
    )
}

/// Each face's mesh area, and how far its triangles' centroids lie off its surface at most.
fn per_face(b: &Brep, m: &Mesh) -> HashMap<scx_tess::FaceIndex, (f64, f64)> {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let surfaces: HashMap<_, _> = b
        .faces()
        .map(|f| (scx_tess::face_index(f.id()), f.surface().clone()))
        .collect();
    let mut out: HashMap<_, (f64, f64)> = HashMap::new();
    for (k, t) in m.triangles.iter().enumerate() {
        let f = m.face_of[k];
        let [a, q, c] = corners(m, t);
        let g = Point3::new(
            (a.x + q.x + c.x) / 3.0,
            (a.y + q.y + c.y) / 3.0,
            (a.z + q.z + c.z) / 3.0,
        );
        let s = &surfaces[&f];
        let at = s
            .invert(g, None, None, &mut budget, &stop)
            .unwrap()
            .foot()
            .at;
        let slot = out.entry(f).or_default();
        slot.0 += tri_area(m, t);
        slot.1 = slot.1.max((s.point(at) - g).length());
    }
    out
}

/// SolidCraft's `trimmed_ruled_loft_faces_mesh_on_their_surfaces`
/// (`crates/kernel-solidcore/src/trimmed_face_mesh_tests.rs`): a lofted tube whose side faces
/// are ruled across and long along the loft, joined to a cylinder of radius 23 across its foot
/// that trims their ends. At the display tolerance no triangle centroid lies more than twice
/// the chord off its face's surface, and every face's mesh area is within 2 % of an eight
/// times finer mesh's (covered once).
#[test]
fn trimmed_ruled_loft_faces_mesh_on_their_surfaces() {
    let shell = body(
        with_cx(|cx| {
            scx_make::cylinder(
                &frame([0.0, -36.5, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
                mm(23.0),
                mm(73.0),
                cx,
            )
        }),
        "cylinder",
    );
    let joined = op(&tube(), &shell, BooleanOp::Union);
    clean(&joined, "joined");
    let tol = (scx_tess::extent(&joined) * 1e-3).max(1e-3);
    let display = per_face(&joined, &mesh(&joined, &MeshTolerance::display(tol)));
    let fine = per_face(&joined, &mesh(&joined, &MeshTolerance::chord(tol / 8.0)));
    assert_eq!(display.len(), joined.faces().count());
    for (f, (area, off)) in &display {
        let fine_area = fine[f].0;
        assert!(
            *off < 2.0 * tol,
            "{f:?}: a triangle lies {off:.2} mm off the surface (tolerance {tol:.2})"
        );
        assert!(
            (area - fine_area).abs() < 0.02 * fine_area,
            "{f:?}: mesh area {area:.0} mm², finer mesh {fine_area:.0} mm²"
        );
    }
}

/// The ISO basic profile's groove for pitch `p` and major diameter `d` in a hole of radius
/// `wall`, as SolidCraft's `iso_groove` (internal) draws it: from 0.1 p inside the wall out to
/// the major radius, a trapezoid in (radius, axial offset).
fn iso_internal_groove(p: f64, d: f64, wall: f64) -> [(f64, f64); 4] {
    let h = p * 3f64.sqrt() / 2.0;
    let slope = fmath::tan(PI / 6.0);
    let r_in = wall.min(d / 2.0 - 5.0 * h / 8.0) - 0.1 * p;
    let (r0, w0, r1, w1) = (
        r_in,
        (p / 8.0 + 2.0 * (d / 2.0 - r_in) * slope) / 2.0,
        d / 2.0,
        p / 16.0,
    );
    [(r0, -w0), (r1, -w1), (r1, w1), (r0, w0)]
}

/// SolidCraft's `a_modelled_thread_in_a_bore_meshes_inside_its_block`
/// (`crates/kernel-solidcore/src/display_plan_tests.rs`, SolidCraft #1995): an M8x1 groove
/// screwed twelve turns from z = -1 through a 7 mm bore in a 20 x 20 x 10 block. The mesh
/// lies inside the block and its volume is the closed form's to the chord: the block less
/// the bore less ten pitches of the groove's section beyond the bore's wall, each
/// `2 pi * integral of r dA` (a screw motion moves the section through that volume a turn,
/// and ten pitches of the block hold ten turns' worth), where SolidCraft held a recorded
/// 3567.1757. At chords 0.1 and 0.01 the mesh is closed and every face's proved chord bound
/// within the chord. SolidCraft's faces-lie-flat area check is its plan's: not restated.
#[test]
fn a_modelled_thread_in_a_bore_meshes_inside_its_block() {
    let (wall, p) = (3.5, 1.0);
    let section = iso_internal_groove(p, 8.0, wall);
    let meridian = frame([0.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let pts: Vec<Point2> = section.iter().map(|&(r, z)| p2(r, z - 1.0)).collect();
    let segs = (0..4)
        .map(|i| Segment::line(pts[i], pts[(i + 1) % 4]))
        .collect();
    let groove_region = Region::new(segs, vec![], Resolution::DEFAULT).unwrap();
    let motion = scx_make::Screw {
        pitch: p,
        turns: 12.0,
        law: vec![],
    };
    let groove = body(
        with_cx(|cx| {
            scx_make::screw(
                &groove_region,
                &meridian,
                scx_make::ScrewAxis::of(&meridian),
                &motion,
                cx,
            )
        }),
        "groove",
    );
    let bore = crate::sc_b13::cylinder([0.0, 0.0, -1.0], wall, 12.0);
    let holed = op(
        &block([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0]),
        &bore,
        BooleanOp::Subtract,
    );
    let threaded = op(&holed, &groove, BooleanOp::Subtract);
    clean(&threaded, "thread in a bore");
    // The groove's section beyond the wall: its half width is linear in the radius.
    let [(r0, w0), (r1, w1)] = [(section[0].0, -section[0].1), (section[1].0, -section[1].1)];
    let width = |r: f64| 2.0 * (w0 + (w1 - w0) * (r - r0) / (r1 - r0));
    // r * width(r) is quadratic: Simpson's rule is exact.
    let mid = (wall + r1) / 2.0;
    let moment = (r1 - wall) / 6.0 * (wall * width(wall) + 4.0 * mid * width(mid) + r1 * width(r1));
    let exact = 4000.0 - PI * wall * wall * 10.0 - 10.0 * 2.0 * PI * moment;
    assert!(
        (volume(&threaded) - exact).abs() < 1e-6 * exact,
        "{} vs {exact}",
        volume(&threaded)
    );
    let m = mesh(&threaded, &MeshTolerance::chord(0.01));
    // Within the block, to its resolution and the accuracy its edges and vertices record
    // (SolidCraft held 1e-6).
    let recorded = threaded
        .edges()
        .filter_map(scx_brep::Edge::accuracy)
        .chain(threaded.vertices().filter_map(scx_brep::Vertex::accuracy))
        .map(|r| r.acc.length().mm())
        .fold(Resolution::DEFAULT.zone().mm(), f64::max);
    for q in &m.positions {
        assert!(
            q.z > -recorded
                && q.z < 10.0 + recorded
                && q.x.abs() < 10.0 + recorded
                && q.y.abs() < 10.0 + recorded,
            "mesh outside the block by more than {recorded}: {q:?}"
        );
    }
    let (v, area) = measure(&m);
    assert!(
        (v - exact).abs() <= 0.01 * area,
        "mesh volume {v}, exact {exact}"
    );
    for tol in [0.1, 0.01] {
        let m = mesh_with(&threaded, &chord(tol)).0;
        assert_eq!(open_sides(&m, 0.0), 0, "chord {tol}");
        for &(f, c) in &m.chord_bound {
            assert!(c.mm() <= tol * 1.05, "chord {tol}: face {f:?} bound {c:?}");
        }
    }
}
