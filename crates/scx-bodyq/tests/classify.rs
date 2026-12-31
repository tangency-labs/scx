// Written for solidcorex. Apache-2.0.
//! `classify_point` judged as outcomes against T10 (`scx_testkit::csg`) and against each
//! face's own side.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use crate::common;

use scx_bodyq::{BodyqError, BodyqRefusal, PointClass, classify_point};
use scx_brep::{Brep, Document, Entity, FaceSide, RegionId, UvSide};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_testkit::bodies::made::{block, cylinder};
use scx_testkit::bodies::{Kind, generate};
use scx_testkit::csg::{Csg, FeatureKind, ProbeSpec, Side, box_points};

/// The coincidence distance the probes are spaced by: the default resolution.
const C: f64 = 1e-5;

fn pt(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

fn class(body: &Brep, p: [f64; 3]) -> PointClass {
    classify_point(body, pt(p), &mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|e| panic!("{p:?}: {e}"))
}

/// Whether `got` is consistent with T10 at `p`: a point on the boundary is within 1.5
/// coincidences of it, a point in a region is not certainly on the other side.
fn agrees(csg: &Csg, solid: RegionId, p: [f64; 3], got: PointClass) -> bool {
    match got {
        PointClass::On(_) => csg.side(p, 1.5 * C) == Side::Band,
        PointClass::In(r) if r == solid => csg.side(p, 1e-9) != Side::Out,
        PointClass::In(r) if r == RegionId::OUTSIDE => csg.side(p, 1e-9) != Side::In,
        _ => false,
    }
}

/// Seeded points through and around each primitive's box, in each frame.
#[test]
fn the_primitives_agree_with_t10() {
    for (name, body, csg) in common::primitives() {
        let solid = common::solid(&body);
        let (lo, hi) = csg.bounds().unwrap();
        let mut ins = 0;
        for p in box_points(lo, hi, 0.2, 1000, 5) {
            let got = class(&body, p);
            assert!(agrees(&csg, solid, p, got), "{name} {p:?}: {got:?}");
            ins += usize::from(got == PointClass::In(solid));
        }
        assert!(ins > 20, "{name}: {ins} inside");
    }
}

/// T10's probes: on each face, edge, vertex, seam and pole, and `1/2`, `2` and `10`
/// coincidences off along each normal and their sums. A point on a feature is `On`, a
/// point two coincidences clear of every feature is `In`, and every answer is consistent
/// with T10.
#[test]
fn the_probes_agree_with_t10() {
    let mut edges = 0;
    for (name, body, csg) in common::primitives() {
        let solid = common::solid(&body);
        let probes = csg.probes(&ProbeSpec {
            seed: 9,
            per_face: 6,
            coincidence: C,
            extent: 10.0,
        });
        let mut on = 0;
        for pr in &probes {
            let got = class(&body, pr.point);
            if pr.offset == 0.0 {
                assert!(
                    matches!(got, PointClass::On(_)),
                    "{name} {:?} {:?}: {got:?}",
                    pr.feature.kind,
                    pr.point
                );
                on += 1;
            }
            // Clear of every feature by two coincidences, the point is in a region. (A probe
            // off an edge along one face's normal can stay on the other face.)
            if csg.side(pr.point, 2.0 * C) != Side::Band {
                assert!(
                    matches!(got, PointClass::In(_)),
                    "{name} {:?} {:?} off {}: {got:?}",
                    pr.feature.kind,
                    pr.point,
                    pr.offset
                );
            }
            assert!(
                agrees(&csg, solid, pr.point, got),
                "{name} {:?} {:?} off {}: {got:?}",
                pr.feature.kind,
                pr.point,
                pr.offset
            );
        }
        assert!(on > 5, "{name}: {on} on");
        edges += probes
            .iter()
            .filter(|p| matches!(p.feature.kind, FeatureKind::Edge | FeatureKind::Vertex))
            .count();
    }
    assert!(edges > 100, "{edges} probes at edges and vertices");
}

/// The pin's `brep_query_cache_lifetime` fixed points, the in-material booleans only:
/// inside the bar, inside the bar near the post, inside the post above the bar, inside
/// both, beyond the bar's open end, and above the bar beside the post.
#[test]
fn the_bar_into_post_fixed_points() {
    let body = common::bar_into_post();
    let solid = common::solid(&body);
    let csg = common::bar_into_post_csg();
    let points = [
        [5.0, 4.0, 3.15],
        [20.0, 8.0, 5.0],
        [40.0, 8.0, 15.0],
        [44.0, 8.0, 5.0],
        [-1.0, 8.0, 5.0],
        [20.0, 8.0, 11.0],
    ];
    let got: Vec<bool> = points
        .iter()
        .map(|&p| class(&body, p) == PointClass::In(solid))
        .collect();
    assert_eq!(got, [true, true, true, true, false, false]);
    let (lo, hi) = csg.bounds().unwrap();
    for p in box_points(lo, hi, 0.1, 600, 2) {
        let got = class(&body, p);
        assert!(agrees(&csg, solid, p, got), "{p:?}: {got:?}");
    }
    // On the rulings where the bar's sides touch the post; in the material where the
    // bar's top would run inside the post's wall.
    for p in [[40.0, 0.0, 5.0], [40.0, 16.0, 5.0], [36.0, 8.0, 10.0]] {
        let got = class(&body, p);
        assert!(agrees(&csg, solid, p, got), "{p:?}: {got:?}");
    }
    assert!(matches!(class(&body, [40.0, 0.0, 5.0]), PointClass::On(_)));
    assert_eq!(class(&body, [36.0, 8.0, 10.0]), PointClass::In(solid));
}

/// The pin's `query/brep.rs` unit-box interior and exterior case.
#[test]
fn the_unit_box_inside_and_out() {
    let body = common::unit_cube();
    assert_eq!(
        class(&body, [0.5, 0.5, 0.5]),
        PointClass::In(common::solid(&body))
    );
    assert_eq!(
        class(&body, [2.0, 2.0, 2.0]),
        PointClass::In(RegionId::OUTSIDE)
    );
}

/// Every testkit kind: just off the middle of each face (where the face's own foot is
/// the point's nearest boundary), each side is the region the face's shell there bounds.
#[test]
fn every_kind_reads_each_face_side() {
    let doc = Document::default();
    let mut checked = 0;
    for kind in Kind::ALL {
        for seed in [0, 1, 2] {
            for size in [1, 2] {
                let g = generate(kind, seed, size).unwrap();
                let body = g.draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
                for face in body.faces() {
                    let Some(uvb) = face.uv_box() else { continue };
                    let uv = uvb.mid();
                    if face.contains_uv(uv) != Some(UvSide::Inside) {
                        continue;
                    }
                    let s = face.surface();
                    let q = s.point(uv);
                    let Some(n) = s.normal(uv, [Approach::Above; 2]) else {
                        continue;
                    };
                    // Only where the face is the point's own: q is on it alone.
                    if class(&body, [q.x, q.y, q.z]) != PointClass::On(Entity::Face(face.id())) {
                        continue;
                    }
                    let d = 1e-3;
                    for (side, k) in [(FaceSide::Front, d), (FaceSide::Back, -d)] {
                        let p = q + n.as_vec() * k;
                        let want = PointClass::In(face.shell(side).region().id());
                        assert_eq!(
                            class(&body, [p.x, p.y, p.z]),
                            want,
                            "{kind:?} seed {seed} size {size} face {:?} {side:?}",
                            face.id()
                        );
                    }
                    checked += 1;
                }
            }
        }
    }
    assert!(checked > 100, "{checked}");
}

#[test]
fn refusals_and_limits() {
    let body = common::unit_cube();
    let p = |x: f64| Point3::new(x, 0.5, 0.5);
    assert_eq!(
        classify_point(&body, p(f64::NAN), &mut Budget::unlimited(), &Stop::new()),
        Err(BodyqError::Refused(BodyqRefusal::NotFinite))
    );
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        classify_point(&body, p(0.5), &mut Budget::unlimited(), &stop),
        Err(BodyqError::Cancelled)
    );
    assert!(matches!(
        classify_point(&body, p(0.5), &mut Budget::new(1), &Stop::new()),
        Err(BodyqError::Exhausted { .. })
    ));
    // Outside the box costs nothing.
    let mut b = Budget::new(0);
    assert_eq!(
        classify_point(&body, p(7.0), &mut b, &Stop::new()),
        Ok(PointClass::In(RegionId::OUTSIDE))
    );
}

/// Research 98 (PF2329 S3, `on_entity`): a face is met within its own accuracy, not its rim's.
/// The unit cube's edge along y = 0 on the top face records 1e-3: a point 5e-4 above the
/// top's middle is outside (the whole rim's reach read it as on the top face), and a point
/// 5e-4 above that edge's middle is on the edge, through the edge's own record.
#[test]
fn a_face_is_met_within_its_own_accuracy_not_its_edges_record() {
    let cube = common::unit_cube();
    let near = |v: f64, w: f64| (v - w).abs() < 1e-2;
    let Some(edge) = cube.edges().find(|e| {
        e.bounding_box()
            .is_some_and(|b| near(b.mid().y, 0.0) && near(b.mid().z, 1.0))
    }) else {
        panic!("the top edge along y = 0")
    };
    let mut d = cube.edit();
    let Some(g) = d.edge_mut(edge.id()) else {
        panic!("edge")
    };
    let Some(acc) = scx_num::units::Accuracy::new(Length::from_mm(1e-3)) else {
        panic!("accuracy")
    };
    g.accuracy = Some(std::sync::Arc::new(scx_num::cert::Recorded {
        acc,
        basis: scx_num::cert::Basis::Measured,
    }));
    let Ok((body, _)) = d.finish(&Document::default()) else {
        panic!("finish")
    };
    let Some(top) = body.faces().find(|f| {
        f.bounding_box()
            .is_some_and(|b| near(b.min().z, 1.0) && near(b.max().z, 1.0))
    }) else {
        panic!("top")
    };
    assert!(
        top.rim_accuracy().is_some_and(|a| a.length().mm() >= 1e-3),
        "the top's rim holds the edge's record"
    );
    assert_eq!(
        class(&body, [0.5, 0.5, 1.0 + 5e-4]),
        PointClass::In(RegionId::OUTSIDE)
    );
    assert_eq!(
        class(&body, [0.5, 0.0, 1.0 + 5e-4]),
        PointClass::On(Entity::Edge(edge.id()))
    );
}

/// A corner's record can reach a point that none of its incident curves' boxes reach.
#[test]
fn a_vertex_can_reach_past_the_boxes_of_its_edges() {
    use scx_num::cert::{Basis, Recorded};
    use scx_num::units::{Accuracy, Length};
    use std::sync::Arc;

    let cube = common::unit_cube();
    let corner = cube
        .vertices()
        .find(|v| v.point() == pt([0.; 3]))
        .unwrap()
        .id();
    let mut draft = cube.edit();
    draft.vertex_mut(corner).unwrap().accuracy = Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(4. * C)).unwrap(),
        basis: Basis::Measured,
    }));
    let (body, _) = draft.finish(&Document::default()).unwrap();
    let p = [-2. * C; 3];
    assert!(
        body.edges()
            .all(|e| !e.bounding_box().unwrap().contains_point(pt(p), 0.))
    );
    let vertex = Entity::Vertex(corner);
    assert_eq!(class(&body, p), PointClass::On(vertex));
    assert_eq!(
        scx_bodyq::edge_or_vertex_at(&body, pt(p), &mut Budget::new(0), &Stop::new()),
        Ok(Some(vertex))
    );
    for shell in body.shells() {
        assert_eq!(
            scx_bodyq::shell_side(
                &body,
                shell.id(),
                pt(p),
                &mut Budget::unlimited(),
                &Stop::new()
            ),
            Ok(None)
        );
    }
    assert_eq!(
        class(&body, [-4.5 * C, p[1], p[2]]),
        PointClass::In(RegionId::OUTSIDE)
    );
    // A stretch or a piece that passes there is where its own points are: never on the vertex.
    for (p, want) in [
        ([-2. * C; 3], PointClass::In(RegionId::OUTSIDE)),
        (
            [2. * C; 3],
            PointClass::In(body.regions().find(|r| r.is_solid()).unwrap().id()),
        ),
        ([2. * C, 2. * C, 0.], class(&cube, [2. * C, 2. * C, 0.])),
        ([3. * C, 0., 0.], class(&cube, [3. * C, 0., 0.])),
    ] {
        let got = scx_bodyq::classify_witness_under(
            &body,
            pt(p),
            scx_num::cert::Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert_eq!(got, Ok(want), "{p:?}");
        assert_eq!(class(&body, p), PointClass::On(vertex), "{p:?}");
    }
}

/// Where the records of several corners reach a point, the lowest id wins, whichever edge holds
/// it, and a corner wins over the face the point lies on. The four corners of a unit cube's
/// bottom record 0.6: each reaches the bottom's middle, which no edge's box holds; then one after
/// another, from the lowest id, records 0.4 and falls short of it.
#[test]
fn the_lowest_of_the_corners_that_reach_a_point_wins() {
    use scx_num::cert::{Basis, Recorded};
    use scx_num::units::{Accuracy, Length};
    use std::sync::Arc;

    let cube = common::unit_cube();
    let bottom: Vec<_> = cube
        .vertices()
        .filter(|v| v.point().z == 0.)
        .map(scx_brep::Vertex::id)
        .collect();
    assert_eq!(bottom.len(), 4);
    let mut records = [0.6; 4];
    for best in 0..bottom.len() {
        let mut draft = cube.edit();
        for (&id, mm) in bottom.iter().zip(records) {
            draft.vertex_mut(id).unwrap().accuracy = Some(Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
                basis: Basis::Measured,
            }));
        }
        let (body, _) = draft.finish(&Document::default()).unwrap();
        assert_eq!(
            class(&body, [0.5, 0.5, 0.]),
            PointClass::On(Entity::Vertex(bottom[best]))
        );
        records[best] = 0.4;
    }
}

/// A point off a corner by up to a coincidence along each axis at once is on its vertex, as
/// the pin's boundary solve takes it (its vertex box grown by the zone, `vertex-box-band` in
/// docs/12): `0.7` coincidence along every axis is `1.21` away. Past the band on one axis it
/// is outside. SolidCraft's `classify_points_handles_hollow_tube_boundary_grid_and_tolerance_band`
/// (points 16 and 17) asks this of a tube's outer and inner corners.
#[test]
fn a_point_within_the_zone_of_a_corner_along_each_axis_is_on_its_vertex() {
    let mm = Length::from_mm(10.0);
    let made = block(&Frame::WORLD, [mm, mm, mm], &Document::default()).unwrap();
    let body = &made.body;
    let off = 0.7 * C;
    for corner in [[0.0, 0.0, 0.0], [10.0, 10.0, 10.0], [10.0, 0.0, 0.0]] {
        let away = |s: f64| corner.map(|x: f64| if x == 0.0 { x - s } else { x + s });
        assert!(
            matches!(class(body, away(off)), PointClass::On(Entity::Vertex(_))),
            "{corner:?}: {:?}",
            class(body, away(off))
        );
        assert_eq!(
            class(body, away(1.2 * C)),
            PointClass::In(RegionId::OUTSIDE),
            "{corner:?}"
        );
    }
    let mut p = [-off, -off, -off];
    p[0] = -1.2 * C;
    assert_eq!(class(body, p), PointClass::In(RegionId::OUTSIDE));
}

/// The body turned by `map`, its accuracies the turn's.
fn turned(body: &Brep, map: &Affine) -> Brep {
    let doc = Document::default();
    let mut d = body.edit();
    d.transform(map, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

/// A point above a turned rod's flat top is outside, though a ray from it along x passes the
/// rim within tolerance (solidcore's #36483 read it as inside). The rod has radius 2 and height
/// 1 and is turned 1.1 about (2, -1, 3). In its own frame the ray runs along `d`, x turned
/// back, falling by 0.004 a unit; each point is 3.5 back along `d` from a point `over` above
/// the rim where `d` leaves the wall radially, so it is `over + 3.5 |d.z|` above the top.
#[test]
fn a_point_above_a_turned_top_is_outside_though_its_ray_passes_the_rim() {
    let turn = |angle| Affine::rotation(Point3::ORIGIN, Vec3::new(2.0, -1.0, 3.0), angle).unwrap();
    let (there, back) = (turn(1.1), turn(-1.1));
    let d = back.apply_vec(Vec3::X);
    assert!(d.z < -0.004 && d.z > -0.0041, "{d:?}");
    let k = 2.0 / fmath::hypot(d.x, d.y);
    let mm = Length::from_mm;
    let rod = cylinder(&Frame::WORLD, mm(2.0), mm(1.0), &Document::default()).unwrap();
    let rod = turned(&rod.body, &there);
    for over in [5e-6, 1.2e-5, 1.8e-5, 1e-3] {
        let p = Point3::new(k * d.x, k * d.y, 1.0 + over) - d * 3.5;
        let p = there.apply(p);
        let got = class(&rod, [p.x, p.y, p.z]);
        assert_eq!(got, PointClass::In(RegionId::OUTSIDE), "{over}");
    }
}

/// A point under a block's lowest edge is outside, though a ray from it along x passes that
/// edge within tolerance. The block, 16 x 14 x 9, is turned 0.35 about y, so its edge at
/// x = 8, z = -4.5 is its lowest line; each point lies `under` that line, `before` it.
#[test]
fn a_point_below_a_turned_block_is_outside_though_its_ray_passes_an_edge() {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::Y, 0.35).unwrap();
    let low = turn.apply(Point3::new(8.0, 1.25, -4.5));
    let at = Frame::new(Point3::new(-8.0, -7.0, -4.5), Vec3::Z, Vec3::X).unwrap();
    let size = [16.0, 14.0, 9.0].map(Length::from_mm);
    let slab = block(&at, size, &Document::default()).unwrap();
    let slab = turned(&slab.body, &turn);
    for before in [0.7, 24.0] {
        for under in [5e-6, 1.1e-5, 1.7e-5, 1e-3] {
            let got = class(&slab, [low.x - before, low.y, low.z - under]);
            assert_eq!(got, PointClass::In(RegionId::OUTSIDE), "{under} {before}");
        }
    }
}

/// A large cap can prune edge groups, but must keep every rim meeting the new point
/// or the new ray, on a warmed body and again after a move with the same edge ids.
#[test]
fn the_perforated_cap_keeps_its_rim_and_its_budget() {
    use scx_num::cert::Proofs;
    use scx_testkit::bodies::made::{Hole, plate};

    let holes: Vec<_> = (0..36)
        .map(|i| Hole {
            centre: [5.0 + f64::from(i % 6) * 10.0, 5.0 + f64::from(i / 6) * 10.0],
            radius: 2.0,
        })
        .collect();
    let made = plate(
        &Frame::WORLD,
        [60.0; 2],
        Length::from_mm(6.0),
        &holes,
        &Document::default(),
    )
    .unwrap();
    let mut body = made.body;
    let shift = Vec3::new(1000.0, -2000.0, 300.0);
    for moved in [false, true] {
        let v = if moved {
            body = turned(&body, &Affine::translation(shift));
            shift
        } else {
            Vec3::new(0.0, 0.0, 0.0)
        };
        let solid = body.regions().find(|r| r.is_solid()).unwrap().id();
        for hole in &holes {
            let [x, y] = hole.centre;
            let witness = |p, max, stop: &Stop| {
                let mut b = Budget::new(max);
                let r = scx_bodyq::classify_witness_under(&body, p, Proofs::Prove, &mut b, stop);
                (r, b.used())
            };
            let stop = Stop::new();
            for z in [3.0, 6.0] {
                for dx in [-2.0 * C, 0.0, 2.0 * C] {
                    let p = Point3::new(x + 2.0 + dx, y, z) + v;
                    let (got, used) = witness(p, u64::MAX, &stop);
                    if dx < 0.0 {
                        assert_eq!(got, Ok(PointClass::In(RegionId::OUTSIDE)));
                    } else if dx > 0.0 && z < 6.0 {
                        assert_eq!(got, Ok(PointClass::In(solid)));
                    } else {
                        assert!(matches!(got, Ok(PointClass::On(_))));
                    }
                    assert_eq!(witness(p, used, &stop), (got, used));
                    if used > 0 {
                        assert!(matches!(
                            witness(p, used - 1, &stop).0,
                            Err(BodyqError::Exhausted { .. })
                        ));
                    }
                }
            }
            stop.set();
            assert_eq!(
                witness(Point3::new(x, y, 3.0) + v, u64::MAX, &stop),
                (Err(BodyqError::Cancelled), 0)
            );
        }
    }
}

/// A plate of `side` by `side` holes, 10 apart.
fn perforated(side: u32) -> Brep {
    use scx_testkit::bodies::made::{Hole, plate};

    let at = |i: u32| 5.0 + f64::from(i) * 10.0;
    let holes: Vec<_> = (0..side * side)
        .map(|i| Hole {
            centre: [at(i % side), at(i / side)],
            radius: 2.0,
        })
        .collect();
    let size = f64::from(side) * 10.0;
    let depth = Length::from_mm(6.0);
    let doc = Document::default();
    plate(&Frame::WORLD, [size; 2], depth, &holes, &doc)
        .unwrap()
        .body
}

/// The tree over a large rim is paid for by its size, the same on a body that has it already; a
/// grant that ends within it leaves nothing behind, and a stop is no refusal of another name.
#[test]
fn a_large_rim_is_paid_for_warm_and_cold() {
    use scx_num::cert::Proofs;

    type Read = fn(&Brep, &mut Budget, &Stop) -> Result<PointClass, BodyqError>;
    let witness_on: Read = |b, budget, stop| {
        let p = Point3::new(10.0, 10.0, 6.0);
        scx_bodyq::classify_witness_under(b, p, Proofs::Prove, budget, stop)
    };
    let ray: Read = |b, budget, stop| {
        let p = Point3::new(10.0, 10.0, 3.0);
        classify_point(b, p, budget, stop)
    };
    let stop = Stop::new();
    for read in [witness_on, ray] {
        let mut spent = Vec::new();
        for side in [6, 12, 24] {
            let body = perforated(side);
            let mut cold = Budget::unlimited();
            let answer = read(&body, &mut cold, &stop).unwrap();
            let used = cold.used();
            for _ in 0..2 {
                let mut warm = Budget::new(used);
                assert_eq!(read(&body, &mut warm, &stop), Ok(answer));
                assert_eq!(warm.used(), used);
            }
            for grant in [0, used / 2, used - 1] {
                let fresh = perforated(side);
                let mut over = Vec::new();
                for b in [&fresh, &fresh, &body] {
                    let mut short = Budget::new(grant);
                    let got = read(b, &mut short, &stop);
                    assert!(matches!(got, Err(BodyqError::Exhausted { .. })), "{got:?}");
                    over.push(short.used());
                }
                assert!(over.iter().all(|&o| o == over[0]), "{over:?}");
                let mut whole = Budget::new(used);
                assert_eq!(read(&fresh, &mut whole, &stop), Ok(answer));
                assert_eq!(whole.used(), used);
            }
            let set = Stop::new();
            set.set();
            for b in [&perforated(side), &body] {
                for grant in [0, u64::MAX] {
                    let mut budget = Budget::new(grant);
                    assert_eq!(read(b, &mut budget, &set), Err(BodyqError::Cancelled));
                    assert_eq!(budget.used(), 0);
                }
            }
            spent.push(used);
        }
        // Four times the holes: about four times the charge.
        assert!(
            spent[1] > 2 * spent[0] && spent[2] > 3 * spent[1],
            "{spent:?}"
        );
        assert!(spent[2] < 6 * spent[1], "{spent:?}");
    }
}

/// Every edge whose box holds the point is a candidate, on each face and at the threshold; a small
/// rim charges nothing.
#[test]
fn rim_candidates_miss_no_edge_and_a_small_rim_is_free() {
    let stop = Stop::new();
    for side in [2, 5, 6, 9] {
        let body = perforated(side);
        for face in body.faces() {
            let large = face.uses().count() >= 32 || face.loops().count() >= 32;
            for at in [
                [3.0, 5.0, 0.0],
                [7.0, 5.0, 6.0],
                [0.0, 0.0, 0.0],
                [5.0, 5.0, 3.0],
            ] {
                let p = Point3::new(at[0], at[1], at[2]);
                let keep = |b: &scx_num::extent3d::Extent3d| b.contains_point(p, 0.0);
                let mut out = Vec::new();
                let mut budget = Budget::unlimited();
                face.rim_candidates::<BodyqError>(&mut out, keep, &mut budget, &stop)
                    .unwrap();
                assert_eq!(budget.used() > 0, large);
                for u in face.uses() {
                    let e = u.edge();
                    if e.bounding_box().is_none_or(|b| keep(&b)) {
                        assert!(out.contains(&e.id()));
                    }
                }
            }
        }
    }
}
