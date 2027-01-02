// Written for solidcorex. Apache-2.0.
//! Rounds that close to a point at one end or both: a net face whose row of points there is
//! one point in space and a whole line in its `uv`. A triangle from that point to two samples
//! of one straight rail has an area in `uv` and none in space.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_brep::op::Scratch;
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{CollapseCause, Net, NurbsSurface, NurbsSurfaceError, ParamAxis};
use scx_record::{Limits, read_text};
use scx_surface::{Plane, Surface};
use scx_tess::{
    Mesh, MeshTolerance, PlanStats, TessSpec, display_mesh, display_plan, extent, face_id, plan,
    tessellate,
};
use scx_testkit::bodies::pole_patch;
use scx_testkit::mesh as oracle;

/// Chords as shares of the body's diagonal, near together: at which of them a triangle along a
/// rail is laid and passes by its rounding is chance.
fn shares() -> impl Iterator<Item = f64> {
    core::iter::successors(Some(0.02), |s| Some(s * 0.965)).take(150)
}

fn read(text: &str) -> Brep {
    read_text(text, &Document::default(), Limits::default()).unwrap()
}

/// `body` meshes at every chord of [`shares`] with no violation (closed, manifold, no triangle
/// without area, no fold), and its volume is the body's within the chord.
fn meshes(name: &str, body: &Brep, exact: f64) {
    let b = body.bounding_box().unwrap();
    let size = (b.max() - b.min()).length();
    for share in shares() {
        let chord = share * size;
        let spec = TessSpec::new(Length::from_mm(chord), body.resolution()).unwrap();
        let m = tessellate(body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let m = oracle::Mesh {
            vertices: m.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
            triangles: m.triangles,
        };
        let bad = oracle::violations(&m, oracle::Limits::default());
        assert!(bad.is_empty(), "{name} at {share}: {bad:?}");
        let gap = oracle::volume_gap(&m, exact, oracle::chord_bound(chord, m.area()));
        assert!(gap.holds(), "{name} at {share}: {gap:?}");
    }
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

/// Two rounds of a block that close at their first row, at one corner of it: a law's radius
/// from 0 to 2 (scx-blend's `rounds_that_all_run_to_zero_at_a_vertex_meet_there`).
#[test]
fn rounds_closed_at_their_first_row_have_no_triangle_along_a_rail() {
    let body = read(include_str!("data/rounds_close_to_a_corner.txt"));
    meshes("first row", &body, volume_of(&body));
}

#[test]
fn a_round_closed_at_its_last_row_has_no_triangle_along_a_rail() {
    let body = read(include_str!("data/round_closed_at_its_last_row.txt"));
    meshes("last row", &body, volume_of(&body));
}

/// Its rails are curved, so no three of their points are on one line.
#[test]
fn a_round_closed_at_both_ends_has_no_triangle_without_area() {
    let body = read(include_str!("data/round_closed_at_both_ends.txt"));
    meshes("both ends", &body, volume_of(&body));
}

/// The display mesh (`MeshTolerance::display_of`, the 20 degree angle) of rounds that close to
/// a point: every face is meshed (PF1806: a blend's face whose net is a pole along its closed
/// row had no angle bound and was left out), the mesh has no violation and holds its volume.
/// The pin builds the round closed at its last row and the corner's rounds alone (it refuses a
/// law that is zero at both ends) and meshes each whole at the display angle.
#[test]
fn rounds_closed_to_a_point_are_meshed_whole_at_the_display_angle() {
    for (name, text) in [
        ("corner", include_str!("data/rounds_close_to_a_corner.txt")),
        (
            "last row",
            include_str!("data/round_closed_at_its_last_row.txt"),
        ),
        (
            "both ends",
            include_str!("data/round_closed_at_both_ends.txt"),
        ),
    ] {
        let body = read(text);
        let size = extent(&body);
        let tol = MeshTolerance::display_of(size);
        let spec = tol.spec(size, body.resolution()).unwrap();
        let (p, _) = display_plan(
            &body,
            &spec,
            scx_num::cert::Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(p.is_whole(), "{name}: {:?}", p.unmeshed);
        let (m, stats) = plan(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(stats.unmeshed.is_empty(), "{name}: {:?}", stats.unmeshed);
        // The angle holds: no two of a triangle's corner normals are farther apart.
        let bound = tol.angle.unwrap();
        for (k, n) in m.normals.iter().enumerate() {
            for (i, j) in [(0, 1), (1, 2), (2, 0)] {
                let turn = angle(n[i], n[j]);
                assert!(
                    turn <= bound * (1.0 + 1e-9),
                    "{name}: triangle {k} turns {turn}"
                );
            }
        }
        let o = oracle::Mesh {
            vertices: m.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
            triangles: m.triangles,
        };
        let bad = oracle::violations(&o, oracle::Limits::default());
        assert!(bad.is_empty(), "{name}: {bad:?}");
        let gap = oracle::volume_gap(
            &o,
            volume_of(&body),
            oracle::chord_bound(tol.chord, o.area()),
        );
        assert!(gap.holds(), "{name}: {gap:?}");
    }
}

/// The sampled display mesh (row PF2598) of the rounds that close to a point, at the display
/// tolerance (the rows SD146 measure): every face is meshed, the mesh has no violation, its
/// volume is the body's within the chord, and every stated sag is within the chord.
#[test]
fn rounds_closed_to_a_point_have_a_sampled_display_mesh() {
    for (name, text) in [
        ("corner", include_str!("data/rounds_close_to_a_corner.txt")),
        (
            "last row",
            include_str!("data/round_closed_at_its_last_row.txt"),
        ),
        (
            "both ends",
            include_str!("data/round_closed_at_both_ends.txt"),
        ),
    ] {
        let body = read(text);
        let size = extent(&body);
        let tol = MeshTolerance::display_of(size);
        let spec = tol.spec(size, body.resolution()).unwrap();
        let (d, stats) =
            display_mesh(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(stats.unmeshed.is_empty(), "{name}: {:?}", stats.unmeshed);
        for (f, s) in d.sag() {
            assert!(
                s.mm() <= tol.chord * (1.0 + 1e-9),
                "{name}: {f:?} sag {s:?}"
            );
        }
        let o = oracle::Mesh {
            vertices: d.positions().iter().map(|p| [p.x, p.y, p.z]).collect(),
            triangles: d.triangles().to_vec(),
        };
        let bad = oracle::violations(&o, oracle::Limits::default());
        assert!(bad.is_empty(), "{name}: {bad:?}");
        let gap = oracle::volume_gap(
            &o,
            volume_of(&body),
            oracle::chord_bound(tol.chord, o.area()),
        );
        assert!(gap.holds(), "{name}: {gap:?}");
    }
}

/// The sampled display mesh sizes each curved face as the pin does (`solidcore-tess`
/// `mesher::size::face_size`: no lattice side longer than a fifth of the body, nor than twice
/// the side its bend asks across it), so it lays about as many triangles as the pin's display
/// mesh of the same body at the same display tolerance: the pin's 624 and 308 (its
/// `solidcore_tess::plan`, measured for row PF2598), 572 (the full round's cylinders and
/// planes, measured for row PF2607) and 774 (the notched block of corpus 1080, its
/// `blend_ordered` replayed in the pin for row PF2633), within 30% above and 40% below (55%
/// below for `last row`, whose collapsed-side NURBS face now uses the structured polar fan and
/// holds the chord and volume bounds — verified in
/// `rounds_closed_to_a_point_have_a_sampled_display_mesh` — in 156 triangles instead of 200 CDT
/// triangles). Read at
/// the bends alone (the lattice no longer than its sag allows) the counts were 412 and 126, and
/// the full round's proved lattice laid 4690. Sized by the second partials' parts off the
/// surface (PF2902: a part along it only moves the point along the surface) the corner and last
/// row lay 440 and 200, against 612 and 226 sized by the whole partials; every triangle is still
/// read to the chord, so fewer than the pin's is the surface needing fewer, not a coarser bound.
#[test]
fn a_sampled_display_mesh_lays_about_the_pins_triangles() {
    for (name, text, pin, min_factor) in [
        (
            "corner",
            include_str!("data/rounds_close_to_a_corner.txt"),
            624.0,
            0.6,
        ),
        (
            "last row",
            include_str!("data/round_closed_at_its_last_row.txt"),
            308.0,
            0.45,
        ),
        (
            "full round",
            include_str!("data/full_round_rails_share_a_run.txt"),
            572.0,
            0.6,
        ),
        (
            "rails",
            include_str!("data/rails_run_along_each_other.txt"),
            774.0,
            0.6,
        ),
    ] {
        let body = read(text);
        let size = extent(&body);
        let spec = MeshTolerance::display_of(size)
            .spec(size, body.resolution())
            .unwrap();
        let (d, _) = display_mesh(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let n = d.triangles().len() as f64;
        assert!(
            (min_factor * pin..=1.3 * pin).contains(&n),
            "{name}: {n} triangles, the pin {pin}"
        );
    }
}

/// The sampled display mesh caps each edge at the smaller size of its two faces, as the pin
/// does (`mesher/mod.rs` `edge_h`, each face's `mesher::size::face_size`, a plane's none), and
/// both faces of an edge, and of a straight edge running back along another, meet on the same
/// nodes (PF2633): the notched block of corpus 1080 and the full round, whose rails each run
/// along a plane's edge, mesh with no crack, and no triangle on the notched block's cylinders
/// is longer than 1.5 times their faces' display size (3.719; the uncapped edges left 40 mm
/// sides, a rail's whole length), nor sags off them more than it did before PF4069.
#[test]
fn a_sampled_display_mesh_caps_an_edge_at_its_faces_size() {
    for (name, text, longest) in [
        (
            "rails",
            include_str!("data/rails_run_along_each_other.txt"),
            // The pin's longest there is 4.421; the ruled chart squeezed along the rulings
            // (PF4069) joins rows a size apart across a step and a half: 5.22.
            Some((1.5 * 3.719, SAG)),
        ),
        (
            "full round",
            include_str!("data/full_round_rails_share_a_run.txt"),
            None,
        ),
    ] {
        let body = read(text);
        let size = extent(&body);
        let spec = MeshTolerance::display_of(size)
            .spec(size, body.resolution())
            .unwrap();
        let (d, _) = display_mesh(&body, &spec, &mut Budget::unlimited(), &Stop::new())
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        let o = oracle::Mesh {
            vertices: d.positions().iter().map(|p| [p.x, p.y, p.z]).collect(),
            triangles: d.triangles().to_vec(),
        };
        let bad = oracle::violations(&o, oracle::Limits::default());
        assert!(bad.is_empty(), "{name}: {bad:?}");
        let Some((longest, most_sag)) = longest else {
            continue;
        };
        let mut sag = 0.0f64;
        let curved: Vec<bool> = body
            .faces()
            .map(|f| !matches!(f.surface(), Surface::Plane(_)))
            .collect();
        for (t, f) in d.triangles().iter().zip(d.face_of()) {
            if !curved.get(f.index()).copied().unwrap_or(false) {
                continue;
            }
            let p = t.map(|i| d.positions()[i as usize]);
            if let Surface::Cylinder(c) = body.face(face_id(*f)).unwrap().surface() {
                let off = |q: Point3| {
                    let l = c.frame().to_local(q);
                    (c.radius().mm() - (l.x * l.x + l.y * l.y).sqrt()).abs()
                };
                let mid = |a: Point3, b: Point3| a + (b - a) * 0.5;
                let centre = p[0] + ((p[1] - p[0]) + (p[2] - p[0])) * (1.0 / 3.0);
                for q in [mid(p[0], p[1]), mid(p[1], p[2]), mid(p[2], p[0]), centre] {
                    sag = sag.max(off(q));
                }
            }
            for k in 0..3 {
                let side = (p[(k + 1) % 3] - p[k]).length();
                assert!(
                    side <= longest,
                    "{name}: face {f:?} side {side} past {longest}"
                );
            }
        }
        assert!(sag <= most_sag, "{name}: sag {sag} past {most_sag}");
    }
}

/// The most the rails' cylinders sagged off their display mesh before PF4069 (0.0616652).
const SAG: f64 = 0.061_666;

/// The bodies' scale (mm), the pin's `L`.
const L: f64 = 10.0;

/// [`pole_patch`]'s solid of degree `n` (its patch, face 0, a pole of order `n`) and its
/// volume.
fn patch_solid(n: usize) -> (Brep, f64) {
    let doc = Document::default();
    let (d, exact) = pole_patch(n, &doc).unwrap();
    (d.finish(&doc).map_err(|u| u.cause).unwrap().0, exact)
}

/// The mesh and stats of `body` at a display chord for its size, checked by the oracle and
/// against its volume.
fn display(body: &Brep, exact: f64) -> (Mesh, PlanStats) {
    let chord = 0.002 * L * 3f64.sqrt();
    let spec = TessSpec::new(Length::from_mm(chord), body.resolution()).unwrap();
    let (m, stats) = plan(body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(stats.unmeshed.is_empty(), "{:?}", stats.unmeshed);
    let o = oracle::Mesh {
        vertices: m.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
        triangles: m.triangles.clone(),
    };
    let bad = oracle::violations(&o, oracle::Limits::default());
    assert!(bad.is_empty(), "{bad:?}");
    let gap = oracle::volume_gap(&o, exact, oracle::chord_bound(chord, o.area()));
    assert!(gap.holds(), "{gap:?}");
    (m, stats)
}

/// Each corner at the origin of a triangle of face 0: its triangle and normal.
fn pole_corners(m: &Mesh) -> Vec<(usize, Vec3)> {
    let mut out = Vec::new();
    for (k, t) in m.triangles.iter().enumerate() {
        if m.face_of[k].index() != 0 {
            continue;
        }
        for (i, &c) in t.iter().enumerate() {
            if m.positions[c as usize] == Point3::new(0.0, 0.0, 0.0) {
                out.push((k, m.normals[k][i]));
            }
        }
    }
    out
}

/// The angle between `a` and `b` (rad), exact to rounding at any angle.
fn angle(a: Vec3, b: Vec3) -> f64 {
    scx_num::fmath::atan2(a.cross(b).length(), a.dot(b))
}

/// The pin's `a_pole_of_order_two_or_three_has_the_exact_limit_normal_per_triangle`, its
/// order-three patch: nothing is averaged, and every triangle's corner at the pole has the
/// closed-form limit normal, `-e_x`, to rounding (before, the normal at its middle).
#[test]
fn a_pole_of_order_three_has_the_exact_limit_normal_per_triangle() {
    let (body, exact) = patch_solid(3);
    let (m, stats) = display(&body, exact);
    assert!(
        stats.averaged_poles.is_empty(),
        "{:?}",
        stats.averaged_poles
    );
    let corners = pole_corners(&m);
    assert!(!corners.is_empty());
    let worst = corners
        .iter()
        .map(|(_, n)| angle(*n, Vec3::new(-1.0, 0.0, 0.0)))
        .fold(0.0, f64::max);
    assert!(worst < 1e-12, "{worst:e} rad off the limit");
}

/// The pin's `a_pole_of_order_four_is_meshed_with_its_triangles_mean_normal_and_named`: the
/// net refuses the limit of a pole of order four, so every corner there has the area-weighted
/// mean of the normals of the face's triangles at the pole point, near the surface's own limit
/// (`-e_x`), and the stats name the pole with the net's reason.
#[test]
fn a_pole_of_order_four_is_meshed_with_its_triangles_mean_normal_and_named() {
    let (body, exact) = patch_solid(4);
    let (m, stats) = display(&body, exact);
    let [a] = stats.averaged_poles.as_slice() else {
        panic!("{:?}", stats.averaged_poles);
    };
    assert_eq!(a.face.index(), 0);
    assert_eq!(a.point, Point3::new(0.0, 0.0, 0.0));
    assert!(!a.uv.is_empty() && a.uv.iter().all(|q| q.x == 0.0), "{a:?}");
    assert!(
        matches!(
            a.reason,
            NurbsSurfaceError::Collapse(CollapseCause::HighOrderPole { .. })
        ),
        "{a:?}"
    );
    let corners = pole_corners(&m);
    assert!(!corners.is_empty());
    let mut sum = Vec3::new(0.0, 0.0, 0.0);
    for (k, t) in m.triangles.iter().enumerate() {
        let q = t.map(|i| m.positions[i as usize]);
        if m.face_of[k].index() == 0 && q.contains(&Point3::new(0.0, 0.0, 0.0)) {
            sum += (q[1] - q[0]).cross(q[2] - q[0]);
        }
    }
    for (k, n) in corners {
        assert!(angle(n, sum) < 1e-12, "triangle {k}: {n:?}");
        assert!(
            angle(n, Vec3::new(-1.0, 0.0, 0.0)) < 10f64.to_radians(),
            "{n:?}"
        );
    }
}

/// The display plan of the order-`n` patch solid: face 0's pole nodes.
fn plan_poles(n: usize) -> Vec<scx_tess::PoleRule> {
    let (body, _) = patch_solid(n);
    let chord = 0.002 * L * 3f64.sqrt();
    let spec = TessSpec::new(Length::from_mm(chord), body.resolution()).unwrap();
    let (p, _) = display_plan(
        &body,
        &spec,
        scx_num::cert::Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let face = p.faces.iter().find(|f| f.face.index() == 0).unwrap();
    // Every pole node is fixed, at the pole's point.
    for q in &face.poles {
        let k = q.node as usize;
        assert!(k < face.fixed.len());
        assert_eq!(face.fixed[k], Point3::new(0.0, 0.0, 0.0));
    }
    face.poles.iter().map(|q| q.rule).collect()
}

/// The plan side of the pin's `a_pole_of_order_two_or_three_has_the_exact_limit_normal_per_triangle`:
/// a pole of order three is a `PoleNode` with the limit rule on each triangle's copy (the
/// shader's step does not give its normal), along the collapsed parameter.
#[test]
fn a_plans_pole_of_order_three_is_named_with_the_limit_rule() {
    let rules = plan_poles(3);
    assert!(!rules.is_empty());
    assert!(
        rules
            .iter()
            .all(|r| matches!(r, scx_tess::PoleRule::Limit { .. })),
        "{rules:?}"
    );
}

/// The plan side of the pin's `a_pole_of_order_four_is_meshed_with_its_triangles_mean_normal_and_named`:
/// the refused limit is one `Averaged` node.
#[test]
fn a_plans_pole_of_order_four_is_one_averaged_node() {
    let rules = plan_poles(4);
    assert_eq!(rules, vec![scx_tess::PoleRule::Averaged]);
}

// ---- Poles of the pin's `Kind::Tangent` and `Kind::Cone` revolutions (TG row, bodyq 10) ----
//
// The pin builds these two as open shells of quarter turns. Here each is a whole closed solid
// of revolution, the net's face first and a flat disc cap on its rim, so the mesh is also held
// to the volume of the solid. The net is the rational one a record holds a revolution as:
// degree (2, 2), the profile in u from the apex `O` to the rim, the whole turn in v as four
// rational quarter arcs on `v` in `[0, 1]`.

/// The turn's control points `(x, y, weight)`: four rational quarter arcs of the unit circle.
fn ring() -> [[f64; 3]; 9] {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    [
        [1.0, 0.0, 1.0],
        [1.0, 1.0, w],
        [0.0, 1.0, 1.0],
        [-1.0, 1.0, w],
        [-1.0, 0.0, 1.0],
        [-1.0, -1.0, w],
        [0.0, -1.0, 1.0],
        [1.0, -1.0, w],
        [1.0, 0.0, 1.0],
    ]
}

fn turn_knots() -> KnotVector {
    let k = [
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    KnotVector::new(2, k.to_vec()).unwrap()
}

fn unit_knots() -> KnotVector {
    KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap()
}

/// The angle about z (rad, `[0, 2 pi)`) of the turn's point at `v`: the quarter arc `(1, 0),
/// (1, 1), (0, 1)` with weights `1, cos 45, 1` has `tan = (b1 + b2) / (b0 + b1)` in Bernstein
/// terms (the pin's `pole_faces::angle`), turned a quarter for each arc.
fn turn_angle(v: f64) -> f64 {
    let k = (v * 4.0).floor().clamp(0.0, 3.0);
    let t = v * 4.0 - k;
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let (b0, b1, b2) = ((1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t) * w, t * t);
    scx_num::fmath::atan2(b1 + b2, b0 + b1) + k * core::f64::consts::FRAC_PI_2
}

/// The `v` in `[0, 1]` at the angle `theta` (rad, any): [`turn_angle`] is increasing, so
/// bisection to the last bit.
fn turn_parameter(theta: f64) -> f64 {
    let tau = core::f64::consts::TAU;
    let theta = theta.rem_euclid(tau);
    let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if turn_angle(mid) < theta {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// The profile's control points `(r, z)` from the apex: the pin's `r = z^2 / L` (tangent to the
/// axis there) and `r = z` as `(L s^2, L s^2)` (a cone whose apex is of third order).
fn tangent_profile() -> [[f64; 2]; 3] {
    [[0.0, 0.0], [0.0, 0.5 * L], [L, L]]
}
fn cone_profile() -> [[f64; 2]; 3] {
    [[0.0, 0.0], [0.0, 0.0], [L, L]]
}

/// The revolution's net: row `i` the profile's point `i`, column `j` the turn's.
fn turned(profile: [[f64; 2]; 3]) -> NurbsSurface<3> {
    let ring = ring();
    let (mut pts, mut ws) = (Vec::new(), Vec::new());
    for [r, z] in profile {
        for [x, y, w] in ring {
            pts.push([r * x, r * y, z]);
            ws.push(w);
        }
    }
    let net = Net::new(3, 9, pts).unwrap();
    let weights = Net::new(3, 9, ws).unwrap();
    NurbsSurface::new(unit_knots(), turn_knots(), net, Some(weights)).unwrap()
}

/// The meridian at `v` (a corner of the ring: weight 1) and the rim, as curves.
fn meridian(profile: [[f64; 2]; 3], v: f64) -> Curve {
    let a = ring()[(v * 8.0).round() as usize];
    let pts = profile.map(|[r, z]| [r * a[0], r * a[1], z]).to_vec();
    Curve::Nurbs(Arc::new(NurbsCurve::new(unit_knots(), pts, None).unwrap()))
}

fn rim() -> Curve {
    let ring = ring();
    let pts = ring.iter().map(|a| [L * a[0], L * a[1], L]).collect();
    let ws = ring.iter().map(|a| a[2]).collect();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(turn_knots(), pts, Some(ws)).unwrap(),
    ))
}

/// The segment of the uv plane from `from` to `to` as the pcurve over `[0, 1]`.
fn seg(from: [f64; 2], to: [f64; 2]) -> UseGeom {
    UseGeom::Pcurve {
        curve: Curve2::Line(
            Line2::new(
                Point2::new(from[0], from[1]),
                Vec2::new(to[0] - from[0], to[1] - from[1]),
            )
            .unwrap(),
        ),
        interval: Extent1d::new(0.0, 1.0).unwrap(),
    }
}

/// The solid of revolution of `profile` about z, cut at `z = L`: `volume` its closed form. The
/// net's face is face 0, the disc on `z = L` face 1. The net's natural normal `S_u x S_v` points
/// toward the axis (`-e_r`, both profiles), into the solid, so the face has the solid behind it.
fn revolution_solid(profile: [[f64; 2]; 3]) -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let r = d.add_region(true).unwrap();
    let inside = d.add_shell(ShellRecord::new(r)).unwrap();
    let o = d
        .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
        .unwrap();
    let a = d
        .add_vertex(VertexRecord::new(Point3::new(L, 0.0, L)))
        .unwrap();
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let curve = |curve: Curve| EdgeShape::Curve {
        curve,
        interval: unit,
    };
    let seam = d
        .add_edge(EdgeGeom::new(curve(meridian(profile, 0.0)), [o, a]))
        .unwrap();
    let rim_e = d.add_edge(EdgeGeom::new(curve(rim()), [a, a])).unwrap();
    let pole = d
        .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [o, o]))
        .unwrap();
    let (fw, rv) = (Sense::Forward, Sense::Reversed);
    // The net's loop in its uv, counter-clockwise: the seam up, the rim round, the seam back
    // down at v = 1, the pole.
    let uses = vec![
        EdgeUse::new(seam, fw, seg([0.0, 0.0], [1.0, 0.0])),
        EdgeUse::new(rim_e, fw, seg([1.0, 0.0], [1.0, 1.0])),
        EdgeUse::new(seam, rv, seg([0.0, 1.0], [1.0, 1.0])),
        EdgeUse::new(pole, fw, seg([0.0, 1.0], [0.0, 0.0])),
    ];
    let net = Surface::Nurbs(Arc::new(turned(profile)));
    d.add_face(FaceRecord::new(
        net,
        [inside, outside],
        vec![LoopRecord::new(uses)],
    ))
    .unwrap();
    let top = Surface::Plane(Plane::new(
        Frame::new(
            Point3::new(0.0, 0.0, L),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ));
    let loops = d.exact_loops(&top, &[vec![(rim_e, fw)]], &doc).unwrap();
    d.add_face(FaceRecord::new(top, [outside, inside], loops))
        .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// Each of face 0's triangles' corner at the origin, with the angle of the other two corners'
/// parameters in the turn: their mean `v` is the corner's foot on the pole's row, as the net's
/// limit reads it (the way in comes from the row's point at the other corners' mean).
fn pole_feet(m: &Mesh) -> Vec<(Vec3, f64)> {
    let mut out = Vec::new();
    for (k, t) in m.triangles.iter().enumerate() {
        if m.face_of[k].index() != 0 {
            continue;
        }
        for (i, &c) in t.iter().enumerate() {
            if m.positions[c as usize] != Point3::new(0.0, 0.0, 0.0) {
                continue;
            }
            let mut vs: Vec<f64> = t
                .iter()
                .enumerate()
                .filter(|&(j, _)| j != i)
                .map(|(_, &j)| m.positions[j as usize])
                .map(|p| turn_parameter(scx_num::fmath::atan2(p.y, p.x)))
                .collect();
            // A corner on the seam reads as `v = 0` from its place; on a triangle by the seam's
            // far side (the others near 1) it is the face's own `v = 1`.
            if vs.iter().any(|v| *v > 0.5) {
                for v in &mut vs {
                    *v = if *v < 1e-9 { 1.0 } else { *v };
                }
            }
            let v = vs.iter().sum::<f64>() / vs.len() as f64;
            out.push((m.normals[k][i], turn_angle(v)));
        }
    }
    out
}

/// A revolution about z of `profile`, whose pole at the apex has the closed-form outward limit
/// normal `outward(theta)` at the point of the pole `theta` round: every copy of the pole in
/// a triangle has it to rounding, none is averaged, and the mesh holds the solid's `volume`.
fn assert_revolution_limit(profile: [[f64; 2]; 3], volume: f64, outward: impl Fn(f64) -> Vec3) {
    let body = revolution_solid(profile);
    let (m, stats) = display(&body, volume);
    assert!(
        stats.averaged_poles.is_empty(),
        "{:?}",
        stats.averaged_poles
    );
    let feet = pole_feet(&m);
    // A triangle fan round the pole: a good number of copies, each its own.
    assert!(feet.len() > 8, "{} copies", feet.len());
    let worst = feet
        .iter()
        .map(|&(n, th)| angle(n, outward(th)))
        .fold(0.0, f64::max);
    assert!(worst < 1e-12, "{worst:e} rad off the limit");
}

/// The pin's `Kind::Tangent` (`a_pole_of_order_two_or_three_has_the_exact_limit_normal_per_
/// triangle`): `r = z^2 / L` turned about z. At the apex `S_s x S_theta = L^2 (-s^2 cos, -s^2
/// sin, 2 s^3)`, the first term that does not vanish is `-L^2 e_r`: the limit normal is `-e_r`
/// along every way in, outward from the solid `r <= z^2 / L` it is `+e_r(theta)` at the point
/// of the pole `theta` round. The solid's volume is `pi L^3 / 5`.
#[test]
fn a_pole_tangent_to_the_axis_has_the_limit_normal_of_each_of_its_triangles() {
    assert_revolution_limit(
        tangent_profile(),
        core::f64::consts::PI * L * L * L / 5.0,
        |th| Vec3::new(scx_num::fmath::cos(th), scx_num::fmath::sin(th), 0.0),
    );
}

/// The pin's `Kind::Cone`: the cone `r = z` parameterised as `(L s^2, L s^2)`, the profile's
/// first two control points one, so the apex is of third order. `S_s x S_theta = 2 L^2 s^3
/// (-e_r + e_z)`: the limit `(-cos, -sin, 1) / sqrt 2` turns with the meridian, outward from the
/// solid `r <= z` it is `(cos, sin, -1) / sqrt 2`. The solid's volume is `pi L^3 / 3`.
#[test]
fn an_apex_of_third_order_has_the_limit_normal_of_each_of_its_triangles() {
    let r = core::f64::consts::FRAC_1_SQRT_2;
    assert_revolution_limit(
        cone_profile(),
        core::f64::consts::PI * L * L * L / 3.0,
        |th| Vec3::new(scx_num::fmath::cos(th) * r, scx_num::fmath::sin(th) * r, -r),
    );
}

/// The cone `r = z` (the apex of third order) on the one closed net of [`turned`], as a sheet of
/// two half faces cut along the meridians at `v = 1/4` and `3/4`: face 0 runs from `3/4` across
/// the net's end to `1/4 + 1` (the net is periodic in v, [`NurbsSurface::with_period`]), with its
/// rim in two edges that meet at `v = 1`, face 1 is `[1/4, 3/4]`. The pin's `closed_cone`.
fn closed_cone() -> Brep {
    let doc = Document::default();
    let profile = cone_profile();
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let at = |x: f64, y: f64| VertexRecord::new(Point3::new(x, y, L));
    let o = d
        .add_vertex(VertexRecord::new(Point3::new(0.0, 0.0, 0.0)))
        .unwrap();
    let [p0, p25, p75] = [at(L, 0.0), at(0.0, L), at(0.0, -L)].map(|v| d.add_vertex(v).unwrap());
    let ext = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
    let unit = ext(0.0, 1.0);
    let piece = |curve: Curve, interval: Extent1d| EdgeShape::Curve { curve, interval };
    let m75 = d
        .add_edge(EdgeGeom::new(
            piece(meridian(profile, 0.75), unit),
            [o, p75],
        ))
        .unwrap();
    let m25 = d
        .add_edge(EdgeGeom::new(
            piece(meridian(profile, 0.25), unit),
            [o, p25],
        ))
        .unwrap();
    let rim_a = d
        .add_edge(EdgeGeom::new(piece(rim(), ext(0.75, 1.0)), [p75, p0]))
        .unwrap();
    let rim_b = d
        .add_edge(EdgeGeom::new(piece(rim(), ext(0.0, 0.25)), [p0, p25]))
        .unwrap();
    let rim_c = d
        .add_edge(EdgeGeom::new(piece(rim(), ext(0.25, 0.75)), [p25, p75]))
        .unwrap();
    let pole0 = d
        .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [o, o]))
        .unwrap();
    let pole1 = d
        .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [o, o]))
        .unwrap();
    // A rim piece's pcurve is the line `u = 1` over the same parameters as the curve, `shift`
    // past the net's end for the piece after it.
    let along = |shift: f64, interval: Extent1d| UseGeom::Pcurve {
        curve: Curve2::Line(Line2::new(Point2::new(1.0, shift), Vec2::new(0.0, 1.0)).unwrap()),
        interval,
    };
    let (fw, rv) = (Sense::Forward, Sense::Reversed);
    let net = Surface::Nurbs(Arc::new(turned(profile).with_period(ParamAxis::V).unwrap()));
    let across = vec![
        EdgeUse::new(m75, fw, seg([0.0, 0.75], [1.0, 0.75])),
        EdgeUse::new(rim_a, fw, along(0.0, ext(0.75, 1.0))),
        EdgeUse::new(rim_b, fw, along(1.0, ext(0.0, 0.25))),
        EdgeUse::new(m25, rv, seg([0.0, 1.25], [1.0, 1.25])),
        EdgeUse::new(pole0, fw, seg([0.0, 1.25], [0.0, 0.75])),
    ];
    let within = vec![
        EdgeUse::new(m25, fw, seg([0.0, 0.25], [1.0, 0.25])),
        EdgeUse::new(rim_c, fw, along(0.0, ext(0.25, 0.75))),
        EdgeUse::new(m75, rv, seg([0.0, 0.75], [1.0, 0.75])),
        EdgeUse::new(pole1, fw, seg([0.0, 0.75], [0.0, 0.25])),
    ];
    for uses in [across, within] {
        d.add_face(FaceRecord::new(
            net.clone(),
            [outside, outside],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// A cone on one spline closed along its turn, a face across the net's end (the pin's
/// `a_pole_across_a_closed_spline_s_end_has_the_limit_normal_between_its_corners`): the face's
/// uv runs past the knots' domain, `v` in `[3/4, 5/4]`, and the net's collapse reads its foot
/// there as the periodic net's own (not out of domain, so averaged). No pole is averaged, and
/// every triangle's copy of the apex has the closed-form limit normal `(-cos, -sin, 1) / sqrt 2`
/// of the net's natural side at the point of the pole its other corners' mean `v` is.
#[test]
fn a_pole_across_a_closed_nets_end_has_the_limit_normal_between_its_corners() {
    let body = closed_cone();
    let chord = 0.002 * L * 3f64.sqrt();
    let spec = TessSpec::new(Length::from_mm(chord), body.resolution()).unwrap();
    let (m, stats) = plan(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(stats.unmeshed.is_empty(), "{:?}", stats.unmeshed);
    assert!(
        stats.averaged_poles.is_empty(),
        "{:?}",
        stats.averaged_poles
    );
    let o = Point3::new(0.0, 0.0, 0.0);
    let r = core::f64::consts::FRAC_1_SQRT_2;
    let (mut across, mut copies, mut worst) = (0, 0, 0.0_f64);
    for (k, t) in m.triangles.iter().enumerate() {
        for (i, &c) in t.iter().enumerate() {
            if m.positions[c as usize] != o {
                continue;
            }
            // The other corners' parameters, on the face's own chart: face 0's run from 3/4
            // past 1, so a corner by the seam that reads as 0 is 1, and the ones after it are
            // `v - 1` (an angle in `[0, 1/4]`) a turn on.
            let mut vs: Vec<f64> = (0..3)
                .filter(|&j| j != i)
                .map(|j| m.positions[t[j] as usize])
                .map(|p| turn_parameter(scx_num::fmath::atan2(p.y, p.x)))
                .collect();
            let (lo, hi) = vs
                .iter()
                .fold((f64::MAX, f64::MIN), |(a, b), v| (a.min(*v), b.max(*v)));
            if hi - lo > 0.5 {
                across += 1;
                for v in &mut vs {
                    if *v < 0.5 {
                        *v += 1.0;
                    }
                }
            }
            let v = vs.iter().sum::<f64>() / vs.len() as f64;
            // Past 1 the net's own `v - 1`: the turn's angle repeats.
            let th = turn_angle(if v > 1.0 { v - 1.0 } else { v });
            let want = Vec3::new(
                -scx_num::fmath::cos(th) * r,
                -scx_num::fmath::sin(th) * r,
                r,
            );
            worst = worst.max(angle(m.normals[k][i], want));
            copies += 1;
        }
    }
    assert!(copies > 8, "{copies} copies");
    assert!(
        across > 0,
        "no triangle at the pole lies across the net's end"
    );
    assert!(worst < 1e-12, "{worst:e} rad off the limit");
}

/// A sheet on the doubly curved patch `z = B(u) B(v)` over `[0, 20]^2` (degree 2, the bump
/// `12 mm` at the control point `(3, 3)` of the knots `0, 0, 0, 1/4, 1/2, 3/4, 1, 1, 1`, whose
/// span is `5 < u, v < 20`: the patch is the plane `z = 0` on its rim and for `u` or `v` below
/// `5`), its rim the square, and a hole in the patch's
/// flat corner, where its edges lie on the patch, whose loop folds back past itself: the pin's
/// `a_face_crossing_itself` loop scaled by `4.5` and turned clockwise, its last chord crossing
/// the fold's side. A wrong body of loops that cross on a NURBS face.
fn a_nurbs_face_crossing_itself() -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let corners = |pts: &[[f64; 2]], by: f64| -> Vec<Point3> {
        pts.iter()
            .map(|[x, y]| Point3::new(by * x, by * y, 0.0))
            .collect()
    };
    let rim = corners(&[[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]], 1.0);
    let pin = [
        [0.1, 0.1],
        [0.9, 0.1],
        [0.9, 0.7],
        [0.7, 0.95],
        [0.86, 0.8],
        [0.1, 0.9],
    ];
    let mut fold = corners(&pin, 4.5);
    fold.reverse();
    let mut lp = |pts: Vec<Point3>| {
        let n = pts.len();
        let v: Vec<_> = pts
            .iter()
            .map(|q| d.add_vertex(VertexRecord::new(*q)).unwrap())
            .collect();
        (0..n)
            .map(|k| {
                let (a, b) = (pts[k], pts[(k + 1) % n]);
                let shape = EdgeShape::Curve {
                    curve: Curve::Line(Line::new(a, b - a).unwrap()),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
                let e = d
                    .add_edge(EdgeGeom::new(shape, [v[k], v[(k + 1) % n]]))
                    .unwrap();
                (e, Sense::Forward)
            })
            .collect::<Vec<_>>()
    };
    let loops = [lp(rim), lp(fold)];
    let plane = Surface::Plane(Plane::new(
        Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
    ));
    let records = d.exact_loops(&plane, &loops, &doc).unwrap();
    // The patch over the plane's own `uv` (Greville abscissae: linear in each), the bump at
    // the middle of its net.
    let knots = [0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0];
    let at: Vec<f64> = (0..6)
        .map(|i| 10.0 * (knots[i + 1] + knots[i + 2]))
        .collect();
    let mut pts = Vec::new();
    for (i, &u) in at.iter().enumerate() {
        for (j, &v) in at.iter().enumerate() {
            let p = plane.point(Point2::new(u, v));
            let z = if i == 3 && j == 3 { 12.0 } else { 0.0 };
            pts.push([p.x, p.y, p.z + z]);
        }
    }
    let kv = || KnotVector::new(2, knots.iter().map(|t| 20.0 * t).collect()).unwrap();
    let net = Net::new(6, 6, pts).unwrap();
    let patch = Surface::Nurbs(Arc::new(NurbsSurface::new(kv(), kv(), net, None).unwrap()));
    d.add_face(FaceRecord::new(patch, [outside, outside], records))
        .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The NURBS face whose loops cross is refused by the mesh and filled leniently by the
/// sampled display mesh (the pin's `a_curved_face_crossing_itself_is_filled_on_its_surface`):
/// named with the mesh's refusal, owing the lenient fill, with points inside the face, each
/// on the patch, and each triangle within the chord of it at its stated sag.
#[test]
fn a_sampled_display_mesh_fills_a_nurbs_face_crossing_itself_on_its_surface() {
    use scx_num::cert::Owed;
    use scx_tess::{TessDefect, TessError};
    let body = a_nurbs_face_crossing_itself();
    let face = body.faces().next().unwrap();
    let surface = face.surface().clone();
    let chord = 0.05;
    let spec = TessSpec::new(Length::from_mm(chord), body.resolution()).unwrap();
    let stop = Stop::new();
    let e = tessellate(&body, &spec, &mut Budget::unlimited(), &stop).unwrap_err();
    assert!(
        matches!(e, TessError::Defect(TessDefect::Crossing { .. })),
        "{e:?}"
    );
    let (mesh, stats) = display_mesh(&body, &spec, &mut Budget::unlimited(), &stop).unwrap();
    assert!(stats.unmeshed.is_empty(), "{stats:?}");
    let filled: Vec<_> = stats.lenient.iter().map(|r| (r.face, &r.reason)).collect();
    assert_eq!(filled, [(scx_tess::face_index(face.id()), &e)]);
    assert_eq!(stats.owed, Some(Owed::LenientFill));
    assert!(mesh.triangles().len() > 2);
    // The patch is `(u, v, z)`: each point's `uv` is its `x`, `y`.
    let off = |p: Point3| (surface.point(Point2::new(p.x, p.y)) - p).length();
    let inside = mesh
        .positions()
        .iter()
        .filter(|p| p.x > 0.0 && p.x < 20.0 && p.y > 0.0 && p.y < 20.0 && p.z > 0.0)
        .count();
    assert!(inside > 0, "no point inside on the bump");
    for p in mesh.positions() {
        assert!(off(*p) <= 1e-9, "{p:?} off the patch");
    }
    for (f, s) in mesh.sag() {
        assert!(s.mm() <= chord * (1.0 + 1e-9), "{f:?} sag {s:?}");
    }
}

/// The octant of the ball of radius 1 about the origin with x, y, z >= 0, its round face the
/// pin's one biquadratic patch (#36192): `u` round z from x to y, `v` from the equator to the
/// pole, where the row `v = 1` is one point at a corner of the three-sided face.
fn octant() -> Brep {
    let s = core::f64::consts::FRAC_1_SQRT_2;
    let (w, round) = ([1.0, s, 1.0], [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]);
    let (mut pts, mut ws) = (Vec::new(), Vec::new());
    for i in 0..3 {
        for j in 0..3 {
            pts.push([
                round[i][0] * round[j][0],
                round[i][1] * round[j][0],
                round[j][1],
            ]);
            ws.push(w[i] * w[j]);
        }
    }
    let patch = NurbsSurface::new(
        unit_knots(),
        unit_knots(),
        Net::new(3, 3, pts).unwrap(),
        Some(Net::new(3, 3, ws).unwrap()),
    )
    .unwrap();
    let doc = Document::default();
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let r = d.add_region(true).unwrap();
    let inside = d.add_shell(ShellRecord::new(r)).unwrap();
    let at = [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let [o, x, y, z] = at.map(|[a, b, c]| {
        d.add_vertex(VertexRecord::new(Point3::new(a, b, c)))
            .unwrap()
    });
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let mut edge = |curve: Curve, ends| {
        let shape = EdgeShape::Curve {
            curve,
            interval: unit,
        };
        d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
    };
    let arc = |a: usize, b: usize| {
        let mid = [0, 1, 2].map(|k| at[a][k] + at[b][k]);
        let weights = Some(vec![1.0, s, 1.0]);
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(unit_knots(), vec![at[a], mid, at[b]], weights).unwrap(),
        ))
    };
    let ray = |a: usize| {
        let v = Vec3::new(at[a][0], at[a][1], at[a][2]);
        Curve::Line(Line::new(Point3::ORIGIN, v).unwrap())
    };
    let (equator, east, south) = (
        edge(arc(1, 2), [x, y]),
        edge(arc(2, 3), [y, z]),
        edge(arc(1, 3), [x, z]),
    );
    let (ox, oy, oz) = (
        edge(ray(1), [o, x]),
        edge(ray(2), [o, y]),
        edge(ray(3), [o, z]),
    );
    let pole = d
        .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [z, z]))
        .unwrap();
    let (fw, rv) = (Sense::Forward, Sense::Reversed);
    let uses = vec![
        EdgeUse::new(equator, fw, seg([0.0, 0.0], [1.0, 0.0])),
        EdgeUse::new(east, fw, seg([1.0, 0.0], [1.0, 1.0])),
        EdgeUse::new(pole, fw, seg([1.0, 1.0], [0.0, 1.0])),
        EdgeUse::new(south, rv, seg([0.0, 0.0], [0.0, 1.0])),
    ];
    d.add_face(FaceRecord::new(
        Surface::Nurbs(Arc::new(patch)),
        [outside, inside],
        vec![LoopRecord::new(uses)],
    ))
    .unwrap();
    let flats = [
        (
            [0.0, 0.0, -1.0],
            [1.0, 0.0, 0.0],
            [(oy, fw), (equator, rv), (ox, rv)],
        ),
        (
            [-1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [(oz, fw), (east, rv), (oy, rv)],
        ),
        (
            [0.0, -1.0, 0.0],
            [1.0, 0.0, 0.0],
            [(ox, fw), (south, fw), (oz, rv)],
        ),
    ];
    for (n, a, ring) in flats {
        let v = |c: [f64; 3]| Vec3::new(c[0], c[1], c[2]);
        let plane = Surface::Plane(Plane::new(Frame::new(Point3::ORIGIN, v(n), v(a)).unwrap()));
        let loops = d.exact_loops(&plane, &[ring.to_vec()], &doc).unwrap();
        d.add_face(FaceRecord::new(plane, [outside, inside], loops))
            .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The pin's `a_sphere_octant_with_its_pole_at_a_corner_meshes` and its cone whose seam has no
/// node between the pole and the rim (#36192, from faces of NIST's STC-10 and FTC-10): a face
/// with a pole at a corner is meshed closed at chords as large as the body, drawn and shaped.
/// The truths are the closed forms pi/6 and pi L^3 / 3; both are convex, so a mesh lies inside.
#[test]
fn a_face_with_its_pole_at_a_corner_meshes_at_any_chord() {
    use core::f64::consts::PI;
    let cone = revolution_solid(cone_profile());
    let bodies = [
        ("octant", octant(), PI / 6.0),
        ("cone", cone, PI * L * L * L / 3.0),
    ];
    let mut wrong = Vec::new();
    for (name, body, exact) in &bodies {
        let b = body.bounding_box().unwrap();
        let size = (b.max() - b.min()).length();
        let v = volume_of(body);
        assert!((v - exact).abs() < 1e-9 * exact, "{name}: {v}");
        for chord in [0.01, 0.05, 0.2, 0.5, 1.0, 2.0].map(|share| share * size) {
            for shaped in [false, true] {
                let mut spec = TessSpec::new(Length::from_mm(chord), body.resolution()).unwrap();
                if shaped {
                    spec = spec.with_min_angle(25_f64.to_radians()).unwrap();
                }
                let got = tessellate(body, &spec, &mut Budget::unlimited(), &Stop::new());
                let m = match got {
                    Ok(m) => m,
                    Err(e) => {
                        println!("C30 {name} {chord} {shaped}: {e:?}");
                        wrong.push(format!("{name} {chord} {shaped}: {e:?}"));
                        continue;
                    }
                };
                let m = oracle::Mesh {
                    vertices: m.positions.iter().map(|p| [p.x, p.y, p.z]).collect(),
                    triangles: m.triangles,
                };
                let bad = oracle::violations(&m, oracle::Limits::default());
                let gap = oracle::volume_gap(&m, *exact, oracle::chord_bound(chord, m.area()));
                println!(
                    "C30 {name} {chord} {shaped}: {} triangles, {bad:?}, {gap:?}",
                    m.triangles.len()
                );
                if !bad.is_empty() || !gap.holds() {
                    wrong.push(format!("{name} {chord} {shaped}: {bad:?} {gap:?}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:?}");
}
