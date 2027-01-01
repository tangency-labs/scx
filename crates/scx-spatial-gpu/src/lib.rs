// Written for solidcorex. Apache-2.0.
//! Opt-in WGSL compute shader contract and `std430` storage-buffer packer for
//! SCX spatial broadphase (`D1`, `D10`).
//!
//! Isolated into its own opt-in crate (`scx-spatial-gpu`, mirroring `scx-field-gpu`) so
//! kernel crates stay 100% pure CPU with zero GPU shader or `wgpu` payload, while callers
//! targeting GPU execution can upload [`scx_algo::spatial::SpatialBandSnapshot`] buffers to
//! WGSL/SPIR-V/Metal storage buffers and plug into [`scx_algo::spatial::SpatialSiteOracle`].
//!
//! This crate publishes:
//! - [`BROADPHASE_WGSL`]: the complete `@compute @workgroup_size(64)` WGSL shader source
//!   implementing level-order narrow-band wavefront evaluation over flat-BVH + analytic sites,
//!   with full 64-bit Morton decoding (depths `0..=16`), conservative `f32` ULP margins,
//!   `ExemptEndFace` filtering, and explicit atomic overflow detection.
//! - [`GPU_BUFFER_SPECS`]: binding numbers, byte strides, and alignments for every storage/uniform
//!   buffer in the shader's `@group(0)` bind group.
//! - [`GpuCandidateCounter`]: 16-byte aligned atomic counter + overflow-flag readback block
//!   (`count`, `site_overflow`, `candidate_overflow`, `stack_overflow`).
//! - Compile-time `const` size, alignment, and `offset_of!` assertions guaranteeing that every
//!   `#[repr(C, align(16))]` struct in [`scx_algo::spatial`] matches WGSL `std430` layout
//!   byte-for-byte.
//! - [`GpuStorageBuffers::pack`]: safe little-endian byte packing of a [`SpatialBandSnapshot`] and
//!   active wavefront cell slice ready for direct upload into `wgpu` / Vulkan / Metal storage
//!   buffers.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

use core::mem::{align_of, offset_of, size_of};

use scx_algo::spatial::{
    CandidateSitePair, FlatAnalyticSite, FlatBvhNode, FlatProxyTri, OctreeCellKey, OracleQuery,
    SiteMeta, SpatialBandSnapshot, f64_to_f32_down, f64_to_f32_up,
};

/// Complete WGSL `@compute @workgroup_size(64)` shader implementing the Tier-3 level-order
/// wavefront broadphase over `@group(0) @binding(0..7)`.
pub const BROADPHASE_WGSL: &str = include_str!("wgsl/broadphase.wgsl");

/// Compute workgroup X dimension declared in [`BROADPHASE_WGSL`].
pub const BROADPHASE_WORKGROUP_SIZE_X: u32 = 64;

/// Maximum per-cell active sites tracked in shader thread-local registers before flagging
/// [`GpuCandidateCounter::site_overflow`].
pub const BROADPHASE_MAX_ACTIVE_SITES: u32 = 32;

/// Description of one `@group(0)` binding expected by [`BROADPHASE_WGSL`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GpuBufferLayoutSpec {
    /// `@binding(N)` slot index in `@group(0)`.
    pub binding: u32,
    /// WGSL struct name in [`BROADPHASE_WGSL`].
    pub wgsl_struct: &'static str,
    /// Byte stride of one element (must match Rust `size_of::<T>()`).
    pub stride_bytes: usize,
    /// Required alignment in bytes (must be 16 for `std430` / `uniform` compatibility).
    pub align_bytes: usize,
    /// Whether the shader writes to this buffer (`read_write` vs `read` / `uniform`).
    pub writable: bool,
}

/// Uniform parameter block (`@group(0) @binding(0)`, 48 bytes, 16-byte aligned) matching
/// `struct GpuQueryUniforms` in [`BROADPHASE_WGSL`].
#[derive(Debug, Clone, Copy, PartialEq)]
#[repr(C, align(16))]
pub struct GpuQueryUniforms {
    /// Root octree cube minimum X (rounded down to `f32`).
    pub root_min_x: f32,
    /// Root octree cube minimum Y (rounded down to `f32`).
    pub root_min_y: f32,
    /// Root octree cube minimum Z (rounded down to `f32`).
    pub root_min_z: f32,
    /// Root octree cube edge length (rounded up to `f32`).
    pub root_size: f32,
    /// Global maximum effective radius across active blend chains.
    pub max_r_eff: f32,
    /// Extra world-space margin around active bands.
    pub band_margin: f32,
    /// Number of site metadata records (`sites.len()`).
    pub site_count: u32,
    /// Number of active cells dispatched in this wavefront level.
    pub cell_count: u32,
    /// Number of flat BVH nodes (`nodes.len()`).
    pub node_count: u32,
    /// Number of analytic site records (`analytic.len()`).
    pub analytic_count: u32,
    /// Output capacity of the `out_candidates` storage buffer.
    pub max_candidates: u32,
    /// Explicit padding to 16-byte alignment.
    pub pad0: u32,
}

impl GpuQueryUniforms {
    /// Pack into 48 little-endian bytes matching WGSL `GpuQueryUniforms`.
    #[must_use]
    pub fn to_le_bytes(&self) -> [u8; 48] {
        let mut out = [0u8; 48];
        let write_f32 = |buf: &mut [u8], off: usize, v: f32| {
            let b = v.to_le_bytes();
            if let Some(dst) = buf.get_mut(off..off + 4) {
                dst.copy_from_slice(&b);
            }
        };
        let write_u32 = |buf: &mut [u8], off: usize, v: u32| {
            let b = v.to_le_bytes();
            if let Some(dst) = buf.get_mut(off..off + 4) {
                dst.copy_from_slice(&b);
            }
        };
        write_f32(&mut out, 0, self.root_min_x);
        write_f32(&mut out, 4, self.root_min_y);
        write_f32(&mut out, 8, self.root_min_z);
        write_f32(&mut out, 12, self.root_size);
        write_f32(&mut out, 16, self.max_r_eff);
        write_f32(&mut out, 20, self.band_margin);
        write_u32(&mut out, 24, self.site_count);
        write_u32(&mut out, 28, self.cell_count);
        write_u32(&mut out, 32, self.node_count);
        write_u32(&mut out, 36, self.analytic_count);
        write_u32(&mut out, 40, self.max_candidates);
        write_u32(&mut out, 44, self.pad0);
        out
    }
}

/// Atomic counter & overflow-status block (`@group(0) @binding(6)`, 16 bytes, 16-byte aligned)
/// matching `struct CandidateCounter` in [`BROADPHASE_WGSL`].
///
/// The host inspects [`GpuCandidateCounter::has_overflow`] after readback so any cell exceeding
/// 32 active sites, any BVH stack overflow, or any candidate-buffer overflow triggers an explicit
/// CPU fallback or larger retry rather than silently dropping candidates.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
#[repr(C, align(16))]
pub struct GpuCandidateCounter {
    /// Total candidate pairs attempted (may exceed `max_candidates` on overflow).
    pub count: u32,
    /// Non-zero if any cell had more than [`BROADPHASE_MAX_ACTIVE_SITES`] active sites.
    pub site_overflow: u32,
    /// Non-zero if `count` exceeded `GpuQueryUniforms::max_candidates`.
    pub candidate_overflow: u32,
    /// Non-zero if BVH traversal exceeded the shader stack capacity.
    pub stack_overflow: u32,
}

impl GpuCandidateCounter {
    /// Whether any overflow flag was raised during the shader dispatch.
    #[must_use]
    pub const fn has_overflow(&self) -> bool {
        self.site_overflow != 0 || self.candidate_overflow != 0 || self.stack_overflow != 0
    }

    /// Decode from 16 little-endian bytes read back from `@binding(6)`.
    #[must_use]
    pub const fn from_le_bytes(bytes: [u8; 16]) -> Self {
        let [
            b0,
            b1,
            b2,
            b3,
            b4,
            b5,
            b6,
            b7,
            b8,
            b9,
            b10,
            b11,
            b12,
            b13,
            b14,
            b15,
        ] = bytes;
        Self {
            count: u32::from_le_bytes([b0, b1, b2, b3]),
            site_overflow: u32::from_le_bytes([b4, b5, b6, b7]),
            candidate_overflow: u32::from_le_bytes([b8, b9, b10, b11]),
            stack_overflow: u32::from_le_bytes([b12, b13, b14, b15]),
        }
    }

    /// Encode into 16 little-endian bytes (e.g. zero-initialized before dispatch).
    #[must_use]
    pub const fn to_le_bytes(&self) -> [u8; 16] {
        let [b0, b1, b2, b3] = self.count.to_le_bytes();
        let [b4, b5, b6, b7] = self.site_overflow.to_le_bytes();
        let [b8, b9, b10, b11] = self.candidate_overflow.to_le_bytes();
        let [b12, b13, b14, b15] = self.stack_overflow.to_le_bytes();
        [
            b0, b1, b2, b3, b4, b5, b6, b7, b8, b9, b10, b11, b12, b13, b14, b15,
        ]
    }
}

/// Complete `@group(0)` binding layout contract for [`BROADPHASE_WGSL`].
pub const GPU_BUFFER_SPECS: [GpuBufferLayoutSpec; 8] = [
    GpuBufferLayoutSpec {
        binding: 0,
        wgsl_struct: "GpuQueryUniforms",
        stride_bytes: size_of::<GpuQueryUniforms>(),
        align_bytes: align_of::<GpuQueryUniforms>(),
        writable: false,
    },
    GpuBufferLayoutSpec {
        binding: 1,
        wgsl_struct: "FlatBvhNode",
        stride_bytes: size_of::<FlatBvhNode>(),
        align_bytes: align_of::<FlatBvhNode>(),
        writable: false,
    },
    GpuBufferLayoutSpec {
        binding: 2,
        wgsl_struct: "FlatAnalyticSite",
        stride_bytes: size_of::<FlatAnalyticSite>(),
        align_bytes: align_of::<FlatAnalyticSite>(),
        writable: false,
    },
    GpuBufferLayoutSpec {
        binding: 3,
        wgsl_struct: "FlatProxyTri",
        stride_bytes: size_of::<FlatProxyTri>(),
        align_bytes: align_of::<FlatProxyTri>(),
        writable: false,
    },
    GpuBufferLayoutSpec {
        binding: 4,
        wgsl_struct: "SiteMeta",
        stride_bytes: size_of::<SiteMeta>(),
        align_bytes: align_of::<SiteMeta>(),
        writable: false,
    },
    GpuBufferLayoutSpec {
        binding: 5,
        wgsl_struct: "OctreeCellKey",
        stride_bytes: size_of::<OctreeCellKey>(),
        align_bytes: align_of::<OctreeCellKey>(),
        writable: false,
    },
    GpuBufferLayoutSpec {
        binding: 6,
        wgsl_struct: "CandidateCounter",
        stride_bytes: size_of::<GpuCandidateCounter>(),
        align_bytes: align_of::<GpuCandidateCounter>(),
        writable: true,
    },
    GpuBufferLayoutSpec {
        binding: 7,
        wgsl_struct: "CandidateSitePair",
        stride_bytes: size_of::<CandidateSitePair>(),
        align_bytes: align_of::<CandidateSitePair>(),
        writable: true,
    },
];

// Compile-time WGSL std430 layout verification for every `#[repr(C, align(16))]` record.
const _: () = {
    assert!(size_of::<GpuQueryUniforms>() == 48);
    assert!(align_of::<GpuQueryUniforms>() == 16);
    assert!(offset_of!(GpuQueryUniforms, root_size) == 12);
    assert!(offset_of!(GpuQueryUniforms, max_r_eff) == 16);
    assert!(offset_of!(GpuQueryUniforms, site_count) == 24);
    assert!(offset_of!(GpuQueryUniforms, max_candidates) == 40);

    assert!(size_of::<GpuCandidateCounter>() == 16);
    assert!(align_of::<GpuCandidateCounter>() == 16);
    assert!(offset_of!(GpuCandidateCounter, count) == 0);
    assert!(offset_of!(GpuCandidateCounter, site_overflow) == 4);
    assert!(offset_of!(GpuCandidateCounter, candidate_overflow) == 8);
    assert!(offset_of!(GpuCandidateCounter, stack_overflow) == 12);

    assert!(size_of::<FlatBvhNode>() == 32);
    assert!(align_of::<FlatBvhNode>() == 16);
    assert!(offset_of!(FlatBvhNode, left_or_first) == 12);
    assert!(offset_of!(FlatBvhNode, max) == 16);
    assert!(offset_of!(FlatBvhNode, count_or_right) == 28);

    assert!(size_of::<FlatAnalyticSite>() == 64);
    assert!(align_of::<FlatAnalyticSite>() == 16);
    assert!(offset_of!(FlatAnalyticSite, b) == 16);
    assert!(offset_of!(FlatAnalyticSite, c) == 32);
    assert!(offset_of!(FlatAnalyticSite, site_id) == 48);
    assert!(offset_of!(FlatAnalyticSite, role_and_flags) == 60);

    assert!(size_of::<FlatProxyTri>() == 48);
    assert!(align_of::<FlatProxyTri>() == 16);
    assert!(offset_of!(FlatProxyTri, site_id) == 12);
    assert!(offset_of!(FlatProxyTri, v1) == 16);
    assert!(offset_of!(FlatProxyTri, entity_raw) == 28);
    assert!(offset_of!(FlatProxyTri, v2) == 32);
    assert!(offset_of!(FlatProxyTri, chord_margin) == 44);

    assert!(size_of::<SiteMeta>() == 32);
    assert!(align_of::<SiteMeta>() == 16);
    assert!(offset_of!(SiteMeta, r_eff_min) == 16);
    assert!(offset_of!(SiteMeta, group_id) == 28);

    assert!(size_of::<OctreeCellKey>() == 16);
    assert!(align_of::<OctreeCellKey>() == 16);
    assert!(offset_of!(OctreeCellKey, level) == 8);
    assert!(offset_of!(OctreeCellKey, flags) == 12);

    assert!(size_of::<CandidateSitePair>() == 32);
    assert!(align_of::<CandidateSitePair>() == 16);
    assert!(offset_of!(CandidateSitePair, morton_lo) == 8);
    assert!(offset_of!(CandidateSitePair, box_center) == 16);
    assert!(offset_of!(CandidateSitePair, half_extent) == 28);
};

/// Packed, little-endian `std430` storage buffers ready to upload to a GPU compute pipeline
/// executing [`BROADPHASE_WGSL`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GpuStorageBuffers {
    /// `@binding(0)` uniform buffer (`48` bytes).
    pub uniforms: [u8; 48],
    /// `@binding(1)` flat BVH node buffer (`32 * nodes.len()` bytes).
    pub bvh_nodes: Vec<u8>,
    /// `@binding(2)` analytic site buffer (`64 * analytic.len()` bytes).
    pub analytic_sites: Vec<u8>,
    /// `@binding(3)` proxy triangle buffer (`48 * tris.len()` bytes).
    pub proxy_tris: Vec<u8>,
    /// `@binding(4)` site metadata buffer (`32 * sites.len()` bytes).
    pub site_meta: Vec<u8>,
    /// `@binding(5)` active wavefront octree cell buffer (`16 * cells.len()` bytes).
    pub active_cells: Vec<u8>,
    /// `@binding(6)` zero-initialized atomic counter + overflow flags (`16` bytes).
    pub counter_init: [u8; 16],
    /// Number of compute workgroups (`ceil(cells.len() / 64)`) to dispatch along X.
    pub dispatch_workgroups_x: u32,
}

impl GpuStorageBuffers {
    /// Pack a [`SpatialBandSnapshot`] and wavefront cell frontier into exact `std430` byte
    /// buffers with zero `unsafe`.
    #[must_use]
    pub fn pack(
        snapshot: &SpatialBandSnapshot,
        active_cells: &[OctreeCellKey],
        query: &OracleQuery,
        max_candidates: u32,
    ) -> Self {
        let uniforms = GpuQueryUniforms {
            root_min_x: f64_to_f32_down(snapshot.root_min[0]),
            root_min_y: f64_to_f32_down(snapshot.root_min[1]),
            root_min_z: f64_to_f32_down(snapshot.root_min[2]),
            root_size: f64_to_f32_up(snapshot.root_size),
            max_r_eff: f64_to_f32_up(snapshot.max_r_eff),
            band_margin: f64_to_f32_up(query.active_band_margin.max(0.0)),
            site_count: snapshot.sites.len() as u32,
            cell_count: active_cells.len() as u32,
            node_count: snapshot.nodes.len() as u32,
            analytic_count: snapshot.primitives.len() as u32,
            max_candidates,
            pad0: 0,
        };

        let mut bvh_nodes = Vec::with_capacity(snapshot.nodes.len() * size_of::<FlatBvhNode>());
        for n in &snapshot.nodes {
            bvh_nodes.extend_from_slice(&n.to_le_bytes());
        }

        let mut analytic_sites =
            Vec::with_capacity(snapshot.primitives.len() * size_of::<FlatAnalyticSite>());
        for a in &snapshot.primitives {
            analytic_sites.extend_from_slice(&a.to_le_bytes());
        }

        let mut proxy_tris = Vec::with_capacity(snapshot.tris.len() * size_of::<FlatProxyTri>());
        for t in &snapshot.tris {
            proxy_tris.extend_from_slice(&t.to_le_bytes());
        }

        let mut site_meta = Vec::with_capacity(snapshot.sites.len() * size_of::<SiteMeta>());
        for s in &snapshot.sites {
            site_meta.extend_from_slice(&s.to_le_bytes());
        }

        let mut cells_bytes = Vec::with_capacity(size_of_val(active_cells));
        for c in active_cells {
            cells_bytes.extend_from_slice(&c.to_le_bytes());
        }

        let dispatch_workgroups_x = (active_cells.len() as u32)
            .saturating_add(BROADPHASE_WORKGROUP_SIZE_X - 1)
            / BROADPHASE_WORKGROUP_SIZE_X;

        Self {
            uniforms: uniforms.to_le_bytes(),
            bvh_nodes,
            analytic_sites,
            proxy_tris,
            site_meta,
            active_cells: cells_bytes,
            counter_init: GpuCandidateCounter::default().to_le_bytes(),
            dispatch_workgroups_x,
        }
    }
}

/// Mirror of `morton_decode_3d(lo, hi)` in [`BROADPHASE_WGSL`] so unit tests can verify exact
/// 64-bit `(morton_lo, morton_hi)` parity against [`scx_algo::spatial::morton_decode_3d`] across
/// all octree levels `0..=16`.
#[must_use]
pub fn wgsl_morton_decode_3d(lo: u32, hi: u32) -> [u32; 3] {
    let compact = |x_in: u32, count: u32| -> u32 {
        let mut out: u32 = 0;
        for b in 0..count {
            let bit = (x_in >> (b * 3)) & 1;
            out |= bit << b;
        }
        out
    };
    let ix = compact(lo, 11) | (compact(hi >> 1, 10) << 11);
    let iy = compact(lo >> 1, 11) | (compact(hi >> 2, 10) << 11);
    let iz = compact(lo >> 2, 10) | (compact(hi, 11) << 10);
    [ix, iy, iz]
}

#[cfg(test)]
mod tests {
    use scx_algo::spatial::{
        AnalyticKind, FlatAnalyticSite, FlatProxyTri, OctreeCellKey, OracleQuery, SiteMeta,
        SiteRole, SpatialBandSnapshot, build_flat_bvh, f32_ulp_margin, morton_decode_3d,
        morton_encode_3d,
    };
    use scx_num::budget::{Budget, Stop};

    use super::{
        BROADPHASE_WGSL, GPU_BUFFER_SPECS, GpuCandidateCounter, GpuStorageBuffers,
        wgsl_morton_decode_3d,
    };

    #[test]
    fn gpu_storage_buffers_pack_matches_wgsl_std430_contract() {
        let prim = FlatAnalyticSite {
            a: [0.0, 0.0, 0.0, 0.0],
            b: [0.0, 0.0, 1.0, 0.0],
            c: [0.0, 2.0, 2.0, 0.0],
            site_id: 0,
            entity_raw: 10,
            kind: AnalyticKind::Plane.as_raw(),
            role_and_flags: SiteRole::PrimarySupport.as_raw(),
        };
        let meta = SiteMeta {
            site_id: 0,
            entity_raw: 10,
            role: SiteRole::PrimarySupport.as_raw(),
            flags: 0,
            r_eff_min: 2.0,
            r_eff_max: 2.0,
            chord_margin: 0.0,
            group_id: 0,
        };
        let tri = FlatProxyTri {
            v0: [0.0, 0.0, 0.0],
            site_id: 0,
            v1: [2.0, 0.0, 0.0],
            entity_raw: 10,
            v2: [0.0, 2.0, 0.0],
            chord_margin: 1.0e-3,
        };
        let mut tris = vec![tri];
        let mut budget = Budget::new(10_000);
        let stop = Stop::new();
        let nodes = build_flat_bvh(&mut tris, &mut budget, &stop).unwrap();
        let snapshot = SpatialBandSnapshot {
            root_min: [-2.0, -2.0, -2.0],
            root_size: 8.0,
            max_r_eff: 2.0,
            nodes,
            tris,
            primitives: vec![prim],
            sites: vec![meta],
            active_band_boxes: vec![[-1.0, -1.0, -1.0, 3.0, 3.0, 3.0]],
        };
        let cells = OctreeCellKey::new(0, 0).children();
        let query = OracleQuery::default();
        let packed = GpuStorageBuffers::pack(&snapshot, &cells, &query, 4096);

        assert_eq!(packed.uniforms.len(), GPU_BUFFER_SPECS[0].stride_bytes);
        assert_eq!(
            packed.bvh_nodes.len(),
            snapshot.nodes.len() * GPU_BUFFER_SPECS[1].stride_bytes
        );
        assert_eq!(
            packed.analytic_sites.len(),
            snapshot.primitives.len() * GPU_BUFFER_SPECS[2].stride_bytes
        );
        assert_eq!(
            packed.proxy_tris.len(),
            snapshot.tris.len() * GPU_BUFFER_SPECS[3].stride_bytes
        );
        assert_eq!(
            packed.site_meta.len(),
            snapshot.sites.len() * GPU_BUFFER_SPECS[4].stride_bytes
        );
        assert_eq!(
            packed.active_cells.len(),
            cells.len() * GPU_BUFFER_SPECS[5].stride_bytes
        );
        assert_eq!(packed.counter_init.len(), GPU_BUFFER_SPECS[6].stride_bytes);
        assert_eq!(packed.dispatch_workgroups_x, 1);
        assert!(BROADPHASE_WGSL.contains("@compute @workgroup_size(64)"));
        for spec in GPU_BUFFER_SPECS {
            assert!(
                BROADPHASE_WGSL.contains(spec.wgsl_struct),
                "WGSL missing struct {}",
                spec.wgsl_struct
            );
        }
        // Verify shader includes all 4 PR #4447 point-16 invariants.
        assert!(BROADPHASE_WGSL.contains("site_overflow: atomic<u32>"));
        assert!(BROADPHASE_WGSL.contains("candidate_overflow: atomic<u32>"));
        assert!(BROADPHASE_WGSL.contains("stack_overflow: atomic<u32>"));
        assert!(BROADPHASE_WGSL.contains("fn f32_ulp_margin("));
        assert!(BROADPHASE_WGSL.contains("fn morton_decode_3d("));
        assert!(BROADPHASE_WGSL.contains("ROLE_EXEMPT_END_FACE"));

        // Verify GpuCandidateCounter readback & overflow detection.
        let ok_cnt = GpuCandidateCounter::from_le_bytes(packed.counter_init);
        assert!(!ok_cnt.has_overflow());
        let ov = GpuCandidateCounter {
            count: 50,
            site_overflow: 1,
            candidate_overflow: 0,
            stack_overflow: 0,
        };
        assert!(GpuCandidateCounter::from_le_bytes(ov.to_le_bytes()).has_overflow());
    }

    #[test]
    fn wgsl_morton_64bit_decode_and_ulp_margin_match_cpu_across_levels_0_to_16() {
        for level in 0..=16_u32 {
            let max_coord = (1_u32 << level).saturating_sub(1);
            let samples = [
                (0, 0, 0),
                (max_coord, 0, 0),
                (0, max_coord, 0),
                (0, 0, max_coord),
                (max_coord, max_coord, max_coord),
                (max_coord / 3, (max_coord * 2) / 5, (max_coord * 5) / 7),
            ];
            for (x, y, z) in samples {
                let code = morton_encode_3d(x, y, z);
                let key = OctreeCellKey::new(code, level);
                let wgsl_xyz = wgsl_morton_decode_3d(key.morton_lo, key.morton_hi);
                let cpu_xyz = morton_decode_3d(key.morton());
                assert_eq!(
                    wgsl_xyz, cpu_xyz,
                    "level {level} ({x},{y},{z}): WGSL 64-bit Morton decode diverged from CPU"
                );
                assert_eq!(wgsl_xyz, [x, y, z]);
            }
        }

        // Verify WGSL `f32_ulp_margin` >= CPU `f32_ulp_margin` across coordinates up to 1e5.
        for scale in [0.0_f64, 1.0, 10.0, 1_000.0, 100_000.0] {
            let wgsl_eps = f64::from((scale as f32).abs().max(1.0) * 1.907_348_6e-6_f32 + 1.0e-6);
            let cpu_eps = f32_ulp_margin(scale);
            assert!(
                wgsl_eps + 1.0e-9 >= cpu_eps,
                "scale={scale}: wgsl_eps={wgsl_eps} < cpu_eps={cpu_eps}"
            );
        }
    }

    #[test]
    fn wgsl_has_no_reserved_words_and_balanced_syntax() {
        // W3C WGSL §15.2 Reserved Words (including `meta`, which naga rejects as an identifier).
        const WGSL_RESERVED: &[&str] = &[
            "NULL",
            "Self",
            "abstract",
            "active",
            "alignas",
            "alignof",
            "as",
            "asm",
            "asm_fragment",
            "async",
            "attribute",
            "auto",
            "await",
            "become",
            "cast",
            "catch",
            "class",
            "co_await",
            "co_return",
            "co_yield",
            "coherent",
            "column_major",
            "common",
            "compile",
            "compile_fragment",
            "concept",
            "const_cast",
            "consteval",
            "constexpr",
            "constinit",
            "crate",
            "debugger",
            "decltype",
            "delete",
            "demote",
            "demote_to_helper",
            "do",
            "dynamic_cast",
            "enum",
            "explicit",
            "export",
            "extends",
            "extern",
            "external",
            "fallthrough",
            "filter",
            "final",
            "finally",
            "friend",
            "from",
            "fxgroup",
            "get",
            "goto",
            "groupshared",
            "highp",
            "impl",
            "implements",
            "import",
            "inline",
            "instanceof",
            "interface",
            "layout",
            "lowp",
            "macro",
            "macro_rules",
            "match",
            "mediump",
            "meta",
            "mod",
            "module",
            "move",
            "mut",
            "mutable",
            "namespace",
            "new",
            "nil",
            "noexcept",
            "noinline",
            "nointerpolation",
            "non_coherent",
            "noncoherent",
            "noperspective",
            "null",
            "nullptr",
            "of",
            "operator",
            "package",
            "packoffset",
            "partition",
            "pass",
            "patch",
            "pixelfragment",
            "precise",
            "precision",
            "premerge",
            "priv",
            "protected",
            "pub",
            "public",
            "readonly",
            "ref",
            "regardless",
            "register",
            "reinterpret_cast",
            "require",
            "resource",
            "restrict",
            "self",
            "set",
            "shared",
            "sizeof",
            "smooth",
            "snorm",
            "static",
            "static_assert",
            "static_cast",
            "std",
            "subroutine",
            "super",
            "target",
            "template",
            "this",
            "thread_local",
            "throw",
            "trait",
            "try",
            "type",
            "typedef",
            "typeid",
            "typename",
            "typeof",
            "union",
            "unless",
            "unorm",
            "unsafe",
            "unsized",
            "use",
            "using",
            "varying",
            "virtual",
            "volatile",
            "wgsl",
            "where",
            "with",
            "writeonly",
            "yield",
        ];

        let mut brace_depth = 0_i32;
        let mut paren_depth = 0_i32;
        let mut bracket_depth = 0_i32;

        for (line_no, raw_line) in BROADPHASE_WGSL.lines().enumerate() {
            let code = raw_line.split("//").next().unwrap_or("");
            for ch in code.chars() {
                match ch {
                    '{' => brace_depth += 1,
                    '}' => brace_depth -= 1,
                    '(' => paren_depth += 1,
                    ')' => paren_depth -= 1,
                    '[' => bracket_depth += 1,
                    ']' => bracket_depth -= 1,
                    _ => {}
                }
                assert!(
                    brace_depth >= 0 && paren_depth >= 0 && bracket_depth >= 0,
                    "unbalanced delimiter at line {}",
                    line_no + 1
                );
            }
            for token in code.split(|c: char| !c.is_ascii_alphanumeric() && c != '_') {
                if token.is_empty() {
                    continue;
                }
                assert!(
                    !WGSL_RESERVED.contains(&token),
                    "WGSL reserved word `{token}` found at line {} in broadphase.wgsl",
                    line_no + 1
                );
            }
        }

        assert_eq!(brace_depth, 0, "unclosed brace in broadphase.wgsl");
        assert_eq!(paren_depth, 0, "unclosed paren in broadphase.wgsl");
        assert_eq!(bracket_depth, 0, "unclosed bracket in broadphase.wgsl");
        for spec in GPU_BUFFER_SPECS {
            let binding = format!("@group(0) @binding({})", spec.binding);
            assert!(
                BROADPHASE_WGSL.contains(&binding),
                "missing binding declaration `{binding}` in broadphase.wgsl"
            );
        }
    }
}
