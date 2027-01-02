// Written for solidcorex. Apache-2.0.
//! Pure-CPU, GPU-ready flat Structure-of-Arrays (`SoA`) spatial primitives and pluggable
//! narrow-band broadphase oracle (`D1`, `D10`).
//!
//! This module contains zero GPU dependencies and zero `unsafe` code. Every snapshot record
//! is 16-byte aligned and `#[repr(C)]` with contiguous `u32` indexing and explicit
//! little-endian byte packing so a future optional GPU crate (`scx-blend-gpu`) can upload
//! the exact same [`SpatialBandSnapshot`] buffers to WGSL/SPIR-V/Metal storage buffers and
//! implement [`SpatialSiteOracle`] without altering `scx-blend`'s core API or bit-identical
//! CPU `f64` output.

pub mod bvh;
pub mod oracle;
pub mod types;

pub use bvh::{
    accumulate_proxy_bvh_distances, box_to_box_min_distance, build_flat_bvh,
    cell_overlaps_inflated_box, cell_to_analytic_distance,
};
pub use oracle::{
    CpuSpatialOracle, ExecutorSpatialOracle, OracleQuery, SpatialError, SpatialSiteOracle,
    canonicalize_candidates,
};
pub use types::{
    AnalyticKind, BVH_LEAF_MASK, CandidateSitePair, FlatAnalyticSite, FlatBvhNode, FlatProxyTri,
    OctreeCellKey, SITE_FLAG_CONCAVE, SITE_FLAG_EDGE_1D, SITE_FLAG_HAS_PROXY_TRIS, SiteMeta,
    SiteRole, SpatialBandSnapshot, f32_ulp_margin, f64_to_f32_down, f64_to_f32_up,
    morton_decode_3d, morton_encode_3d,
};

#[cfg(test)]
mod tests {
    use core::num::NonZeroUsize;
    use scx_num::{
        budget::{Budget, Stop},
        extent3d::Extent3d,
        vector3d::Point3,
    };

    use super::*;
    use crate::executor::{Scoped, Serial};

    fn plane_site(
        site_id: u32,
        entity_raw: u32,
        origin: [f32; 3],
        normal: [f32; 3],
        role: SiteRole,
        r: f32,
        group_id: u32,
    ) -> (FlatAnalyticSite, SiteMeta) {
        let prim = FlatAnalyticSite {
            a: [origin[0], origin[1], origin[2], 0.0],
            b: [normal[0], normal[1], normal[2], 0.0],
            c: [0.0, r, r, 0.0],
            site_id,
            entity_raw,
            kind: AnalyticKind::Plane.as_raw(),
            role_and_flags: role.as_raw(),
        };
        let meta = SiteMeta {
            site_id,
            entity_raw,
            role: role.as_raw(),
            flags: 0,
            r_eff_min: r,
            r_eff_max: r,
            chord_margin: 0.0,
            group_id,
        };
        (prim, meta)
    }

    #[test]
    fn morton_3d_round_trips_and_children_stay_ordered() {
        for &(x, y, z) in &[
            (0, 0, 0),
            (1, 0, 0),
            (0, 1, 0),
            (0, 0, 1),
            (7, 13, 29),
            (1023, 511, 2047),
            (0x001F_FFFF, 0x001F_FFFF, 0x001F_FFFF),
        ] {
            let code = morton_encode_3d(x, y, z);
            assert_eq!(morton_decode_3d(code), [x, y, z]);
        }
        let root = OctreeCellKey::new(0, 0);
        let kids = root.children();
        for (i, kid) in kids.iter().enumerate() {
            assert_eq!(kid.level, 1);
            assert_eq!(kid.morton(), i as u64);
        }
    }

    #[test]
    fn repr_c_byte_packing_lengths_match_struct_sizes() {
        let node = FlatBvhNode {
            min: [-1.0, -2.0, -3.0],
            left_or_first: 7,
            max: [1.0, 2.0, 3.0],
            count_or_right: BVH_LEAF_MASK | 2,
        };
        assert_eq!(node.to_le_bytes().len(), size_of::<FlatBvhNode>());
        assert!(node.is_leaf());
        assert_eq!(node.leaf_range(), Some((7, 2)));
        assert_eq!(node.children(), None);

        let (prim, meta) = plane_site(
            0,
            10,
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            SiteRole::PrimarySupport,
            2.0,
            0,
        );
        assert_eq!(prim.to_le_bytes().len(), size_of::<FlatAnalyticSite>());
        assert_eq!(meta.to_le_bytes().len(), size_of::<SiteMeta>());

        let tri = FlatProxyTri {
            v0: [0.0, 0.0, 0.0],
            site_id: 0,
            v1: [1.0, 0.0, 0.0],
            entity_raw: 1,
            v2: [0.0, 1.0, 0.0],
            chord_margin: 0.01,
        };
        assert_eq!(tri.to_le_bytes().len(), size_of::<FlatProxyTri>());

        let key = OctreeCellKey::from_coords(1, 2, 3, 4);
        assert_eq!(key.to_le_bytes().len(), size_of::<OctreeCellKey>());

        let pair = CandidateSitePair {
            site_a: 0,
            site_b: 1,
            morton_lo: 5,
            morton_hi: 0,
            box_center: [1.0, 2.0, 3.0],
            half_extent: 0.5,
        };
        assert_eq!(pair.to_le_bytes().len(), size_of::<CandidateSitePair>());
    }

    #[test]
    fn analytic_distance_intervals_enclose_true_point_distances() {
        let cell =
            Extent3d::from_corners(Point3::new(1.0, 2.0, 3.0), Point3::new(1.5, 2.5, 3.5)).unwrap();
        let center: Point3 = Point3::new(1.25_f64, 2.25_f64, 3.25_f64);

        // Plane z = 0: distance over cell is [3.0, 3.5].
        let (plane, _) = plane_site(
            0,
            0,
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            SiteRole::PrimarySupport,
            1.0,
            0,
        );
        let dp = cell_to_analytic_distance(&cell, &plane);
        assert!(dp.lo <= 3.0 && dp.hi >= 3.5, "plane interval {dp:?}");

        // Sphere centered at origin with radius 1: distance at center = sqrt(1.25^2 + 2.25^2 + 3.25^2) - 1.
        let sphere = FlatAnalyticSite {
            a: [0.0, 0.0, 0.0, 1.0],
            b: [0.0; 4],
            c: [0.0; 4],
            site_id: 0,
            entity_raw: 1,
            kind: AnalyticKind::Sphere.as_raw(),
            role_and_flags: SiteRole::PrimarySupport.as_raw(),
        };
        let ds = cell_to_analytic_distance(&cell, &sphere);
        let true_s =
            ((center.x * center.x + center.y * center.y + center.z * center.z).sqrt() - 1.0).abs();
        assert!(
            ds.lo <= true_s && ds.hi >= true_s,
            "sphere interval {ds:?} vs {true_s}"
        );

        // Cylinder along Z with radius 1: radial distance at center = hypot(1.25, 2.25) - 1.
        let cyl = FlatAnalyticSite {
            a: [0.0, 0.0, 0.0, 1.0],
            b: [0.0, 0.0, 1.0, 0.0],
            c: [0.0; 4],
            site_id: 0,
            entity_raw: 2,
            kind: AnalyticKind::Cylinder.as_raw(),
            role_and_flags: SiteRole::PrimarySupport.as_raw(),
        };
        let dc = cell_to_analytic_distance(&cell, &cyl);
        let true_c = ((center.x * center.x + center.y * center.y).sqrt() - 1.0).abs();
        assert!(
            dc.lo <= true_c && dc.hi >= true_c,
            "cyl interval {dc:?} vs {true_c}"
        );

        // 45-degree Cone along +Z from origin: distance = |rho*cos45 - z*sin45|.
        let s45 = (0.5_f64).sqrt() as f32;
        let cone = FlatAnalyticSite {
            a: [0.0, 0.0, 0.0, s45],
            b: [0.0, 0.0, 1.0, s45],
            c: [0.0; 4],
            site_id: 0,
            entity_raw: 3,
            kind: AnalyticKind::Cone.as_raw(),
            role_and_flags: SiteRole::PrimarySupport.as_raw(),
        };
        let dk = cell_to_analytic_distance(&cell, &cone);
        let rho = (center.x * center.x + center.y * center.y).sqrt();
        let true_k = (rho * f64::from(s45) - center.z * f64::from(s45)).abs();
        assert!(
            dk.lo <= true_k && dk.hi >= true_k,
            "cone interval {dk:?} vs {true_k}"
        );

        // Torus R=3, r=0.5 in XY plane.
        let torus = FlatAnalyticSite {
            a: [0.0, 0.0, 0.0, 3.0],
            b: [0.0, 0.0, 1.0, 0.5],
            c: [0.0; 4],
            site_id: 0,
            entity_raw: 4,
            kind: AnalyticKind::Torus.as_raw(),
            role_and_flags: SiteRole::PrimarySupport.as_raw(),
        };
        let dt = cell_to_analytic_distance(&cell, &torus);
        let true_t = (((rho - 3.0) * (rho - 3.0) + center.z * center.z).sqrt() - 0.5).abs();
        assert!(
            dt.lo <= true_t && dt.hi >= true_t,
            "torus interval {dt:?} vs {true_t}"
        );

        // LineSeg along X from (0,0,0) to (2,0,0): nearest point to center is (1.25, 0, 0).
        let seg = FlatAnalyticSite {
            a: [0.0, 0.0, 0.0, 0.0],
            b: [2.0, 0.0, 0.0, 0.0],
            c: [0.0; 4],
            site_id: 0,
            entity_raw: 5,
            kind: AnalyticKind::LineSeg.as_raw(),
            role_and_flags: SiteRole::HoldLineEdge.as_raw() | SITE_FLAG_EDGE_1D,
        };
        let dl = cell_to_analytic_distance(&cell, &seg);
        let true_l = (center.y * center.y + center.z * center.z).sqrt();
        assert!(
            dl.lo <= true_l && dl.hi >= true_l,
            "seg interval {dl:?} vs {true_l}"
        );

        // ArcSeg circle R=2 in XY plane.
        let arc = FlatAnalyticSite {
            a: [0.0, 0.0, 0.0, 2.0],
            b: [0.0, 0.0, 1.0, 0.0],
            c: [0.0; 4],
            site_id: 0,
            entity_raw: 6,
            kind: AnalyticKind::ArcSeg.as_raw(),
            role_and_flags: SiteRole::HoldLineEdge.as_raw() | SITE_FLAG_EDGE_1D,
        };
        let da = cell_to_analytic_distance(&cell, &arc);
        let true_a = ((rho - 2.0) * (rho - 2.0) + center.z * center.z).sqrt();
        assert!(
            da.lo <= true_a && da.hi >= true_a,
            "arc interval {da:?} vs {true_a}"
        );
    }

    #[test]
    fn flat_bvh_and_cpu_oracle_are_deterministic_across_executors_and_permutations() {
        // Two perpendicular primary planes (x = 0 and y = 0) with radius R = 2.0,
        // plus a chord-bounded NURBS proxy patch at z = 1.8 (foreign obstacle) and
        // an exempt end face at z = 0.0.
        let (p0, m0) = plane_site(
            0,
            100,
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            SiteRole::PrimarySupport,
            2.0,
            0,
        );
        let (p1, m1) = plane_site(
            1,
            101,
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            SiteRole::PrimarySupport,
            2.0,
            1,
        );
        let (p_end, m_end) = plane_site(
            2,
            102,
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            SiteRole::ExemptEndFace,
            0.0,
            2,
        );

        let m_obs = SiteMeta {
            site_id: 3,
            entity_raw: 103,
            role: SiteRole::ForeignObstacle.as_raw(),
            flags: SITE_FLAG_HAS_PROXY_TRIS,
            r_eff_min: 0.0,
            r_eff_max: 0.0,
            chord_margin: 0.05,
            group_id: 3,
        };

        // 12 proxy triangles forming a mesh patch at z = 3.5 above the spine (x=2, y=2, z in [0, 6]).
        let mut tris = Vec::new();
        for ix in 0..3 {
            for iy in 0..2 {
                let x0 = (ix as f32) * 2.0;
                let y0 = (iy as f32) * 2.0;
                let x1 = x0 + 2.0;
                let y1 = y0 + 2.0;
                let z = 3.5_f32;
                tris.push(FlatProxyTri {
                    v0: [x0, y0, z],
                    site_id: 3,
                    v1: [x1, y0, z],
                    entity_raw: 103,
                    v2: [x1, y1, z],
                    chord_margin: 0.05,
                });
                tris.push(FlatProxyTri {
                    v0: [x0, y0, z],
                    site_id: 3,
                    v1: [x1, y1, z],
                    entity_raw: 103,
                    v2: [x0, y1, z],
                    chord_margin: 0.05,
                });
            }
        }
        let stop = Stop::new();
        let mut b_build = Budget::new(200_000);
        let nodes = build_flat_bvh(&mut tris, &mut b_build, &stop).unwrap();
        assert!(!nodes.is_empty());
        assert!(
            b_build.used() >= u64::try_from(tris.len()).unwrap() * 2,
            "build_flat_bvh must charge proportional to triangles/nodes processed, used={}",
            b_build.used()
        );

        // Zero budget and pre-set stop must fail build_flat_bvh cleanly.
        let mut tris_probe = tris.clone();
        let mut b_zero = Budget::new(0);
        assert!(matches!(
            build_flat_bvh(&mut tris_probe, &mut b_zero, &stop),
            Err(SpatialError::Exhausted(_))
        ));
        let stop_set = Stop::new();
        stop_set.set();
        let mut b_ok = Budget::new(200_000);
        assert!(matches!(
            build_flat_bvh(&mut tris_probe, &mut b_ok, &stop_set),
            Err(SpatialError::Stopped(_))
        ));

        let snapshot = SpatialBandSnapshot {
            root_min: [-1.0, -1.0, -1.0],
            root_size: 8.0,
            max_r_eff: 2.0,
            nodes,
            tris,
            primitives: vec![p0, p1, p_end],
            sites: vec![m0, m1, m_end, m_obs],
            active_band_boxes: vec![[0.0, 0.0, 0.0, 4.0, 4.0, 6.0]],
        };
        assert!(snapshot.is_well_formed());

        let oracle = CpuSpatialOracle;
        let query = OracleQuery {
            max_depth: 4,
            min_cell_size: 0.25,
            active_band_margin: 0.5,
            max_frontier_cells: 16_384,
        };

        let mut b_serial = Budget::new(200_000);
        let res_serial = oracle
            .query_with_executor(&snapshot, &query, &Serial, &mut b_serial, &stop)
            .unwrap();
        assert!(!res_serial.is_empty());

        // Must find primary support pair (0, 1) and obstacle interference (0/1, 3),
        // and must NEVER emit pairs involving ExemptEndFace (site 2).
        assert!(res_serial.iter().any(|c| c.site_a == 0 && c.site_b == 1));
        assert!(
            res_serial
                .iter()
                .any(|c| (c.site_a == 0 || c.site_a == 1) && c.site_b == 3)
        );
        assert!(res_serial.iter().all(|c| c.site_a != 2 && c.site_b != 2));

        // Scoped(4) parallel executor must produce bit-identical candidates and budget usage.
        let scoped = Scoped::new(NonZeroUsize::new(4).unwrap());
        let mut b_scoped = Budget::new(200_000);
        let res_scoped = oracle
            .query_with_executor(&snapshot, &query, &scoped, &mut b_scoped, &stop)
            .unwrap();
        assert_eq!(res_serial, res_scoped);
        assert_eq!(b_serial.used(), b_scoped.used());

        // Shuffling, flipping (site_a, site_b), and duplicating candidates must canonicalize identically.
        let mut scrambled = res_serial.clone();
        scrambled.reverse();
        for pair in &mut scrambled {
            core::mem::swap(&mut pair.site_a, &mut pair.site_b);
        }
        scrambled.extend_from_slice(&res_serial);
        canonicalize_candidates(&mut scrambled);
        assert_eq!(scrambled, res_serial);
    }

    #[test]
    fn oracle_respects_budget_and_stop() {
        let (p0, m0) = plane_site(
            0,
            1,
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            SiteRole::PrimarySupport,
            1.0,
            0,
        );
        let (p1, m1) = plane_site(
            1,
            2,
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            SiteRole::PrimarySupport,
            1.0,
            1,
        );
        let snapshot = SpatialBandSnapshot {
            root_min: [-2.0, -2.0, -2.0],
            root_size: 8.0,
            max_r_eff: 1.0,
            nodes: Vec::new(),
            tris: Vec::new(),
            primitives: vec![p0, p1],
            sites: vec![m0, m1],
            active_band_boxes: vec![[-1.0, -1.0, -1.0, 3.0, 3.0, 3.0]],
        };
        let oracle = CpuSpatialOracle;
        let query = OracleQuery {
            max_depth: 5,
            min_cell_size: 0.01,
            active_band_margin: 0.0,
            max_frontier_cells: 65_536,
        };

        // Tiny budget must exhaust cleanly.
        let mut tiny = Budget::new(2);
        let err = oracle
            .query_candidates(&snapshot, &query, &mut tiny, &Stop::new())
            .unwrap_err();
        assert!(matches!(err, SpatialError::Exhausted(_)));

        // Triggered Stop must cancel cleanly.
        let stop = Stop::new();
        stop.set();
        let mut big = Budget::new(100_000);
        let err = oracle
            .query_candidates(&snapshot, &query, &mut big, &stop)
            .unwrap_err();
        assert!(matches!(err, SpatialError::Stopped(_)));
    }

    struct SkippingExecutor;
    impl crate::executor::Executor for SkippingExecutor {
        fn scope(&self, n: usize, f: &(dyn Fn(usize) + Sync)) {
            for i in 1..n {
                f(i);
            }
        }
    }

    struct StopAfterRunExecutor<'a> {
        stop: &'a Stop,
    }
    impl crate::executor::Executor for StopAfterRunExecutor<'_> {
        fn scope(&self, n: usize, f: &(dyn Fn(usize) + Sync)) {
            for i in 0..n {
                f(i);
            }
            self.stop.set();
        }
    }

    #[test]
    fn parallel_wavefront_oracle_matches_cpu_bit_for_bit() {
        let (p0, m0) = plane_site(
            0,
            10,
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            SiteRole::PrimarySupport,
            2.0,
            0,
        );
        let (p1, m1) = plane_site(
            1,
            11,
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            SiteRole::PrimarySupport,
            2.0,
            1,
        );
        let (p2, m2) = plane_site(
            2,
            12,
            [3.0, 0.0, 0.0],
            [-1.0, 0.0, 0.0],
            SiteRole::ForeignObstacle,
            0.0,
            2,
        );
        let snapshot = SpatialBandSnapshot {
            root_min: [-2.0, -2.0, -2.0],
            root_size: 8.0,
            max_r_eff: 2.0,
            nodes: Vec::new(),
            tris: Vec::new(),
            primitives: vec![p0, p1, p2],
            sites: vec![m0, m1, m2],
            active_band_boxes: vec![[-1.0, -1.0, -1.0, 4.0, 4.0, 4.0]],
        };
        let query = OracleQuery {
            max_depth: 4,
            min_cell_size: 0.25,
            active_band_margin: 0.5,
            max_frontier_cells: 65_536,
        };
        let mut b_cpu = Budget::new(1_000_000);
        let cpu = CpuSpatialOracle
            .query_candidates(&snapshot, &query, &mut b_cpu, &Stop::new())
            .unwrap();
        assert!(!cpu.is_empty());
        for t in [1usize, 2, 4] {
            let exec = Scoped::new(NonZeroUsize::new(t).unwrap());
            let par = ExecutorSpatialOracle::new(&exec);
            let mut b_par = Budget::new(1_000_000);
            let got = par
                .query_candidates(&snapshot, &query, &mut b_par, &Stop::new())
                .unwrap();
            assert_eq!(got, cpu, "ExecutorSpatialOracle(threads={t}) diverged");
            assert_eq!(b_par.remaining(), b_cpu.remaining());
        }

        // An executor that skips even a single item must fail explicitly rather than silently
        // dropping the wavefront level's candidates.
        let broken = ExecutorSpatialOracle::new(&SkippingExecutor);
        let mut b_broken = Budget::new(1_000_000);
        let err = broken.query_candidates(&snapshot, &query, &mut b_broken, &Stop::new());
        assert_eq!(err, Err(SpatialError::ExecutorIncomplete));
    }

    #[test]
    fn small_budget_terminates_early_on_large_scene() {
        // 256 foreign plane sites + 2 support planes: a 1/100 budget must abort mid-level
        // instead of executing an entire octree level before charging extra work.
        let mut primitives = Vec::with_capacity(258);
        let mut sites = Vec::with_capacity(258);
        let (p0, m0) = plane_site(
            0,
            1000,
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            SiteRole::PrimarySupport,
            4.0,
            0,
        );
        let (p1, m1) = plane_site(
            1,
            1001,
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            SiteRole::PrimarySupport,
            4.0,
            1,
        );
        primitives.push(p0);
        sites.push(m0);
        primitives.push(p1);
        sites.push(m1);
        for i in 0..256_u32 {
            let sid = i + 2;
            let x = (i as f32) * 2.0;
            let (p, m) = plane_site(
                sid,
                2000 + i,
                [x, 3.0, 0.0],
                [1.0, 0.0, 0.0],
                SiteRole::ForeignObstacle,
                0.0,
                sid,
            );
            primitives.push(p);
            sites.push(m);
        }
        let snapshot = SpatialBandSnapshot {
            root_min: [-4.0, -4.0, -4.0],
            root_size: 520.0,
            max_r_eff: 4.0,
            nodes: Vec::new(),
            tris: Vec::new(),
            primitives,
            sites,
            active_band_boxes: vec![[-2.0, -2.0, -2.0, 516.0, 8.0, 8.0]],
        };
        let query = OracleQuery {
            max_depth: 6,
            min_cell_size: 1.0,
            active_band_margin: 1.0,
            max_frontier_cells: 65_536,
        };
        let mut b_full = Budget::new(50_000_000);
        let full_res = CpuSpatialOracle
            .query_candidates(&snapshot, &query, &mut b_full, &Stop::new())
            .unwrap();
        let full_work = b_full.used();
        assert!(!full_res.is_empty());
        assert!(
            full_work > 10_000,
            "expected substantial full work, got {full_work}"
        );

        for denom in [100_u64, 10, 2] {
            let sub_limit = (full_work / denom).max(16);
            let mut b_sub = Budget::new(sub_limit);
            let err =
                CpuSpatialOracle.query_candidates(&snapshot, &query, &mut b_sub, &Stop::new());
            assert!(
                matches!(err, Err(SpatialError::Exhausted(_))),
                "expected Exhausted at 1/{denom} budget, got {err:?}"
            );
            assert!(
                b_sub.used() <= sub_limit + 8,
                "1/{denom} budget overspent: used {} > limit {sub_limit}",
                b_sub.used()
            );
            if denom == 100 {
                assert!(
                    b_sub.used() < full_work / 20,
                    "1/100 budget did not terminate early: used {} vs full {full_work}",
                    b_sub.used()
                );
            }
        }
    }

    #[test]
    fn snapshot_validation_rejects_bad_band_boxes_and_f32_rounding_is_conservative() {
        let mut snap = SpatialBandSnapshot {
            root_min: [0.0, 0.0, 0.0],
            root_size: 10.0,
            max_r_eff: 1.0,
            nodes: Vec::new(),
            tris: Vec::new(),
            primitives: Vec::new(),
            sites: Vec::new(),
            active_band_boxes: vec![[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]],
        };
        assert!(snap.is_well_formed());
        snap.active_band_boxes = vec![[f32::NAN, 0.0, 0.0, 1.0, 1.0, 1.0]];
        assert!(!snap.is_well_formed());
        snap.active_band_boxes = vec![[2.0, 0.0, 0.0, 1.0, 1.0, 1.0]];
        assert!(!snap.is_well_formed());
        snap.active_band_boxes = vec![[0.0, 0.0, 0.0, f32::INFINITY, 1.0, 1.0]];
        assert!(!snap.is_well_formed());

        // Finite overflow past f32::MAX / -f32::MAX must still round in the conservative direction.
        let down = f64_to_f32_down(1.0e40);
        assert_eq!(down, f32::MAX);
        assert!(f64::from(down) <= 1.0e40);
        let up = f64_to_f32_up(-1.0e40);
        assert_eq!(up, f32::MIN);
        assert!(f64::from(up) >= -1.0e40);

        // Stop must be observed even on a snapshot with fewer than 2 sites.
        snap.active_band_boxes = vec![[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]];
        let stop = Stop::new();
        stop.set();
        let mut budget = Budget::new(100);
        let err = CpuSpatialOracle.query_candidates(
            &snap,
            &OracleQuery {
                max_depth: 4,
                min_cell_size: 1.0,
                active_band_margin: 0.5,
                max_frontier_cells: 64,
            },
            &mut budget,
            &stop,
        );
        assert!(matches!(err, Err(SpatialError::Stopped(_))));
    }

    #[test]
    fn oracle_exact_budget_depth21_seed_box_and_partial_work() {
        // 1. Depth-21 Morton bounds stay within the unit root, and depth 22 is rejected.
        let key21 = OctreeCellKey::from_coords(2_097_151, 0, 0, 21);
        let b21 = key21.bounds([0.0, 0.0, 0.0], 1.0).unwrap();
        assert!(b21.min().x >= 0.0 && b21.max().x <= 1.0 + 1.0e-15);
        assert!(
            OctreeCellKey::new(0, 22)
                .bounds([0.0, 0.0, 0.0], 1.0)
                .is_none()
        );

        // 2. Exact-budget completion on a 16-site root-only query succeeds (no off-by-one).
        let mut primitives = Vec::with_capacity(16);
        let mut sites = Vec::with_capacity(16);
        for i in 0..16u32 {
            let (p, m) = plane_site(
                i,
                100 + i,
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                SiteRole::PrimarySupport,
                0.5,
                i,
            );
            primitives.push(p);
            sites.push(m);
        }
        let snap = SpatialBandSnapshot {
            root_min: [-1.0, -1.0, -1.0],
            root_size: 2.0,
            max_r_eff: 0.5,
            nodes: Vec::new(),
            tris: Vec::new(),
            primitives,
            sites,
            active_band_boxes: vec![[-1.0, -1.0, -1.0, 1.0, 1.0, 1.0]],
        };
        let query = OracleQuery {
            max_depth: 0,
            min_cell_size: 2.0,
            active_band_margin: 0.5,
            max_frontier_cells: 64,
        };
        let mut b_full = Budget::new(100_000);
        let pairs_full = CpuSpatialOracle
            .query_candidates(&snap, &query, &mut b_full, &Stop::new())
            .unwrap();
        assert_eq!(pairs_full.len(), 120);
        let exact_cost = b_full.used();
        let mut b_exact = Budget::new(exact_cost);
        let pairs_exact = CpuSpatialOracle
            .query_candidates(&snap, &query, &mut b_exact, &Stop::new())
            .unwrap();
        assert_eq!(pairs_exact, pairs_full);
        assert_eq!(b_exact.used(), exact_cost);

        // 3. Partial wavefront work is accounted when an executor stops after running a level.
        let stop = Stop::new();
        let stopper = StopAfterRunExecutor { stop: &stop };
        let mut b_stop = Budget::new(100_000);
        let err = ExecutorSpatialOracle::new(&stopper)
            .query_candidates(&snap, &query, &mut b_stop, &stop)
            .unwrap_err();
        assert!(matches!(err, SpatialError::Stopped(_)));
        assert!(
            b_stop.used() > 0,
            "partial wavefront work must be charged on Stopped"
        );

        // 4. Large-coordinate f32 seed box must still enclose both f64 corners of the cell.
        let (pa, ma) = plane_site(
            0,
            10,
            [100_000_000.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            SiteRole::PrimarySupport,
            0.5,
            0,
        );
        let (pb, mb) = plane_site(
            1,
            11,
            [100_000_001.0, 0.0, 0.0],
            [-1.0, 0.0, 0.0],
            SiteRole::ForeignObstacle,
            0.0,
            1,
        );
        let far_snap = SpatialBandSnapshot {
            root_min: [100_000_000.0, 0.0, 0.0],
            root_size: 2.0,
            max_r_eff: 0.5,
            nodes: Vec::new(),
            tris: Vec::new(),
            primitives: vec![pa, pb],
            sites: vec![ma, mb],
            active_band_boxes: vec![[
                f64_to_f32_down(100_000_000.0),
                0.0,
                0.0,
                f64_to_f32_up(100_000_002.0),
                2.0,
                2.0,
            ]],
        };
        let mut b_far = Budget::new(10_000);
        let far_pairs = CpuSpatialOracle
            .query_candidates(&far_snap, &query, &mut b_far, &Stop::new())
            .unwrap();
        assert_eq!(far_pairs.len(), 1);
        let seed = far_pairs.first().copied().unwrap();
        let lo_x = f64::from(seed.box_center[0]) - f64::from(seed.half_extent);
        let hi_x = f64::from(seed.box_center[0]) + f64::from(seed.half_extent);
        assert!(
            lo_x <= 100_000_000.0 && hi_x >= 100_000_002.0,
            "seed x bounds [{lo_x}, {hi_x}] failed to enclose [100000000, 100000002]"
        );

        // 5. Non-finite fields in sites, primitives, tris, or nodes must return InvalidSnapshot.
        let (p0, m0) = plane_site(
            0,
            10,
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            SiteRole::PrimarySupport,
            1.0,
            0,
        );
        let (p1, m1) = plane_site(
            1,
            11,
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            SiteRole::PrimarySupport,
            1.0,
            1,
        );
        let base_snap = SpatialBandSnapshot {
            root_min: [0.75, 0.75, 0.75],
            root_size: 0.5,
            max_r_eff: 1.0,
            nodes: vec![FlatBvhNode {
                min: [0.0, 0.0, 0.0],
                left_or_first: 0,
                max: [1.0, 1.0, 1.0],
                count_or_right: BVH_LEAF_MASK | 1,
            }],
            tris: vec![FlatProxyTri {
                v0: [0.0, 0.0, 0.0],
                site_id: 0,
                v1: [1.0, 0.0, 0.0],
                entity_raw: 10,
                v2: [0.0, 1.0, 0.0],
                chord_margin: 0.0,
            }],
            primitives: vec![p0, p1],
            sites: vec![m0, m1],
            active_band_boxes: vec![[0.0, 0.0, 0.0, 2.0, 2.0, 2.0]],
        };
        assert!(base_snap.is_well_formed());
        let mut b_ok = Budget::new(10_000);
        assert_eq!(
            CpuSpatialOracle
                .query_candidates(&base_snap, &query, &mut b_ok, &Stop::new())
                .unwrap()
                .len(),
            1
        );

        let mut bad_site = base_snap.clone();
        bad_site.sites.first_mut().unwrap().r_eff_max = f32::NAN;
        assert!(!bad_site.is_well_formed());
        let mut b_bad = Budget::new(10_000);
        assert_eq!(
            CpuSpatialOracle.query_candidates(&bad_site, &query, &mut b_bad, &Stop::new()),
            Err(SpatialError::InvalidSnapshot)
        );

        let mut bad_prim = base_snap.clone();
        bad_prim.primitives.first_mut().unwrap().a[0] = f32::NAN;
        assert!(!bad_prim.is_well_formed());
        assert_eq!(
            CpuSpatialOracle.query_candidates(&bad_prim, &query, &mut b_bad, &Stop::new()),
            Err(SpatialError::InvalidSnapshot)
        );

        let mut bad_tri = base_snap.clone();
        bad_tri.tris.first_mut().unwrap().v0[0] = f32::INFINITY;
        assert!(!bad_tri.is_well_formed());
        assert_eq!(
            CpuSpatialOracle.query_candidates(&bad_tri, &query, &mut b_bad, &Stop::new()),
            Err(SpatialError::InvalidSnapshot)
        );

        let mut bad_node = base_snap.clone();
        bad_node.nodes.first_mut().unwrap().min[0] = f32::NAN;
        assert!(!bad_node.is_well_formed());
        assert_eq!(
            CpuSpatialOracle.query_candidates(&bad_node, &query, &mut b_bad, &Stop::new()),
            Err(SpatialError::InvalidSnapshot)
        );

        // 6. Non-empty proxy_tris with empty bvh_nodes must return InvalidSnapshot.
        let mut tris_without_bvh = base_snap.clone();
        tris_without_bvh.nodes.clear();
        assert!(!tris_without_bvh.is_well_formed());
        assert_eq!(
            CpuSpatialOracle.query_candidates(&tris_without_bvh, &query, &mut b_bad, &Stop::new()),
            Err(SpatialError::InvalidSnapshot)
        );

        // 7. Cyclic BVH child links (self-loop and 2-node cycle) must return InvalidSnapshot.
        let mut self_loop = base_snap.clone();
        self_loop.nodes = vec![FlatBvhNode {
            min: [0.0, 0.0, 0.0],
            left_or_first: 0,
            max: [1.0, 1.0, 1.0],
            count_or_right: 0,
        }];
        assert!(!self_loop.is_well_formed());
        assert_eq!(
            CpuSpatialOracle.query_candidates(&self_loop, &query, &mut b_bad, &Stop::new()),
            Err(SpatialError::InvalidSnapshot)
        );

        let mut two_cycle = base_snap;
        two_cycle.nodes = vec![
            FlatBvhNode {
                min: [0.0, 0.0, 0.0],
                left_or_first: 1,
                max: [1.0, 1.0, 1.0],
                count_or_right: 1,
            },
            FlatBvhNode {
                min: [0.0, 0.0, 0.0],
                left_or_first: 0,
                max: [1.0, 1.0, 1.0],
                count_or_right: 0,
            },
        ];
        assert!(!two_cycle.is_well_formed());
        assert_eq!(
            CpuSpatialOracle.query_candidates(&two_cycle, &query, &mut b_bad, &Stop::new()),
            Err(SpatialError::InvalidSnapshot)
        );
    }
}
