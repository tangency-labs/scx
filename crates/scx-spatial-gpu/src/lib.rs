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
    SiteMeta, SpatialBandSnapshot, SpatialError, f64_to_f32_down, f64_to_f32_up,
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

    /// Decode from 48 little-endian bytes produced by [`Self::to_le_bytes`].
    #[must_use]
    pub const fn from_le_bytes(bytes: [u8; 48]) -> Self {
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
            b16,
            b17,
            b18,
            b19,
            b20,
            b21,
            b22,
            b23,
            b24,
            b25,
            b26,
            b27,
            b28,
            b29,
            b30,
            b31,
            b32,
            b33,
            b34,
            b35,
            b36,
            b37,
            b38,
            b39,
            b40,
            b41,
            b42,
            b43,
            b44,
            b45,
            b46,
            b47,
        ] = bytes;
        Self {
            root_min_x: f32::from_le_bytes([b0, b1, b2, b3]),
            root_min_y: f32::from_le_bytes([b4, b5, b6, b7]),
            root_min_z: f32::from_le_bytes([b8, b9, b10, b11]),
            root_size: f32::from_le_bytes([b12, b13, b14, b15]),
            max_r_eff: f32::from_le_bytes([b16, b17, b18, b19]),
            band_margin: f32::from_le_bytes([b20, b21, b22, b23]),
            site_count: u32::from_le_bytes([b24, b25, b26, b27]),
            cell_count: u32::from_le_bytes([b28, b29, b30, b31]),
            node_count: u32::from_le_bytes([b32, b33, b34, b35]),
            analytic_count: u32::from_le_bytes([b36, b37, b38, b39]),
            max_candidates: u32::from_le_bytes([b40, b41, b42, b43]),
            pad0: u32::from_le_bytes([b44, b45, b46, b47]),
        }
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
///
/// Every storage buffer (`bvh_nodes`, `analytic_sites`, `proxy_tris`, `site_meta`,
/// `active_cells`) is guaranteed to contain at least one element (`>= stride_bytes`) so WebGPU
/// bind-group creation never fails on analytic-only or spline-only scenes. When the logical input
/// slice is empty, [`GpuStorageBuffers::pack`] writes a single zero-initialized sentinel element
/// while keeping the corresponding logical count in [`GpuQueryUniforms`] equal to `0` so
/// [`BROADPHASE_WGSL`] never reads the sentinel.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GpuStorageBuffers {
    /// `@binding(0)` uniform buffer (`48` bytes).
    pub uniforms: [u8; 48],
    /// `@binding(1)` flat BVH node buffer (`32 * nodes.len().max(1)` bytes).
    pub bvh_nodes: Vec<u8>,
    /// `@binding(2)` analytic site buffer (`64 * analytic.len().max(1)` bytes).
    pub analytic_sites: Vec<u8>,
    /// `@binding(3)` proxy triangle buffer (`48 * tris.len().max(1)` bytes).
    pub proxy_tris: Vec<u8>,
    /// `@binding(4)` site metadata buffer (`32 * sites.len().max(1)` bytes).
    pub site_meta: Vec<u8>,
    /// `@binding(5)` active wavefront octree cell buffer (`16 * cells.len().max(1)` bytes).
    pub active_cells: Vec<u8>,
    /// `@binding(6)` zero-initialized atomic counter + overflow flags (`16` bytes).
    pub counter_init: [u8; 16],
    /// Number of compute workgroups (`ceil(cells.len() / 64)`) to dispatch along X.
    pub dispatch_workgroups_x: u32,
}

impl GpuStorageBuffers {
    /// Validate `snapshot.is_well_formed()` (including finite fields, non-empty BVH when proxy
    /// triangles are present, and acyclic BVH child links) and pack into exact `std430` byte
    /// buffers with zero `unsafe`.
    ///
    /// Prefer this entry point before dispatching [`BROADPHASE_WGSL`]: the GPU shader has no work
    /// budget, so a cyclic BVH could otherwise loop indefinitely.
    ///
    /// # Errors
    ///
    /// Returns [`SpatialError::InvalidSnapshot`] if `snapshot.is_well_formed()` is `false`.
    pub fn try_pack(
        snapshot: &SpatialBandSnapshot,
        active_cells: &[OctreeCellKey],
        query: &OracleQuery,
        max_candidates: u32,
    ) -> Result<Self, SpatialError> {
        if !snapshot.is_well_formed() {
            return Err(SpatialError::InvalidSnapshot);
        }
        Ok(Self::pack(snapshot, active_cells, query, max_candidates))
    }

    /// Pack a [`SpatialBandSnapshot`] and wavefront cell frontier into exact `std430` byte
    /// buffers with zero `unsafe`.
    ///
    /// Callers must ensure [`SpatialBandSnapshot::is_well_formed`] holds before uploading to the
    /// GPU (or call [`Self::try_pack`] to check it automatically), since [`BROADPHASE_WGSL`] relies
    /// on in-range indices and an acyclic BVH.
    ///
    /// Empty storage buffers (for example `bvh_nodes` and `proxy_tris` on an analytic-only body)
    /// are padded with one zero-initialized element so every binding satisfies WebGPU's non-empty
    /// storage-buffer requirement, while [`GpuQueryUniforms`] preserves the exact logical `0`
    /// count.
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

        let mut bvh_nodes =
            Vec::with_capacity(snapshot.nodes.len().max(1) * size_of::<FlatBvhNode>());
        if snapshot.nodes.is_empty() {
            bvh_nodes.resize(size_of::<FlatBvhNode>(), 0);
        } else {
            for n in &snapshot.nodes {
                bvh_nodes.extend_from_slice(&n.to_le_bytes());
            }
        }

        let mut analytic_sites =
            Vec::with_capacity(snapshot.primitives.len().max(1) * size_of::<FlatAnalyticSite>());
        if snapshot.primitives.is_empty() {
            analytic_sites.resize(size_of::<FlatAnalyticSite>(), 0);
        } else {
            for a in &snapshot.primitives {
                analytic_sites.extend_from_slice(&a.to_le_bytes());
            }
        }

        let mut proxy_tris =
            Vec::with_capacity(snapshot.tris.len().max(1) * size_of::<FlatProxyTri>());
        if snapshot.tris.is_empty() {
            proxy_tris.resize(size_of::<FlatProxyTri>(), 0);
        } else {
            for t in &snapshot.tris {
                proxy_tris.extend_from_slice(&t.to_le_bytes());
            }
        }

        let mut site_meta = Vec::with_capacity(snapshot.sites.len().max(1) * size_of::<SiteMeta>());
        if snapshot.sites.is_empty() {
            site_meta.resize(size_of::<SiteMeta>(), 0);
        } else {
            for s in &snapshot.sites {
                site_meta.extend_from_slice(&s.to_le_bytes());
            }
        }

        let mut cells_bytes =
            Vec::with_capacity(active_cells.len().max(1) * size_of::<OctreeCellKey>());
        if active_cells.is_empty() {
            cells_bytes.resize(size_of::<OctreeCellKey>(), 0);
        } else {
            for c in active_cells {
                cells_bytes.extend_from_slice(&c.to_le_bytes());
            }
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

    #[test]
    fn wgsl_role_and_kind_constants_match_rust_enums() {
        use std::collections::BTreeMap;

        let mut consts: BTreeMap<&str, u32> = BTreeMap::new();
        for raw_line in BROADPHASE_WGSL.lines() {
            let line = raw_line.split("//").next().unwrap_or("").trim();
            let Some(rest) = line.strip_prefix("const ") else {
                continue;
            };
            let Some((lhs, rhs)) = rest.split_once('=') else {
                continue;
            };
            let Some((name, ty)) = lhs.split_once(':') else {
                continue;
            };
            if ty.trim() != "u32" {
                continue;
            }
            let val_str = rhs
                .trim()
                .trim_end_matches(';')
                .trim()
                .trim_end_matches('u');
            let parsed = if let Some(hex) = val_str.strip_prefix("0x") {
                u32::from_str_radix(hex, 16).ok()
            } else {
                val_str.parse::<u32>().ok()
            };
            if let Some(v) = parsed {
                consts.insert(name.trim(), v);
            }
        }

        let role_expected = [
            ("ROLE_PRIMARY_SUPPORT", SiteRole::PrimarySupport.as_raw()),
            ("ROLE_SMOOTH_CONT", SiteRole::SmoothContinuation.as_raw()),
            ("ROLE_HOLD_LINE_EDGE", SiteRole::HoldLineEdge.as_raw()),
            ("ROLE_EXEMPT_END_FACE", SiteRole::ExemptEndFace.as_raw()),
            ("ROLE_FOREIGN_OBSTACLE", SiteRole::ForeignObstacle.as_raw()),
        ];
        for (name, expected) in role_expected {
            assert_eq!(
                consts.get(name).copied(),
                Some(expected),
                "WGSL constant {name} must equal Rust SiteRole raw value {expected}"
            );
        }

        let kind_expected = [
            ("KIND_PLANE", AnalyticKind::Plane.as_raw()),
            ("KIND_CYLINDER", AnalyticKind::Cylinder.as_raw()),
            ("KIND_CONE", AnalyticKind::Cone.as_raw()),
            ("KIND_SPHERE", AnalyticKind::Sphere.as_raw()),
            ("KIND_TORUS", AnalyticKind::Torus.as_raw()),
            ("KIND_LINE_SEG", AnalyticKind::LineSeg.as_raw()),
            ("KIND_ARC_SEG", AnalyticKind::ArcSeg.as_raw()),
        ];
        for (name, expected) in kind_expected {
            assert_eq!(
                consts.get(name).copied(),
                Some(expected),
                "WGSL constant {name} must equal Rust AnalyticKind raw value {expected}"
            );
        }

        assert_eq!(consts.get("GROUP_NONE").copied(), Some(u32::MAX));
        assert_eq!(
            consts.get("MAX_ACTIVE_SITES").copied(),
            Some(super::BROADPHASE_MAX_ACTIVE_SITES)
        );
        assert_eq!(consts.get("MAX_BVH_STACK").copied(), Some(64));
    }

    fn wgsl_f32_ulp_margin(scale: f32) -> f32 {
        scale.abs().max(1.0) * 1.907_348_6e-6_f32 + 1.0e-6_f32
    }

    fn wgsl_cell_bounds(
        params: &super::GpuQueryUniforms,
        cell: OctreeCellKey,
    ) -> ([f32; 3], [f32; 3]) {
        let coords = wgsl_morton_decode_3d(cell.morton_lo, cell.morton_hi);
        let shift = cell.level.min(16);
        let cell_step = params.root_size / (1_u32 << shift) as f32;
        let lo_raw = [
            params.root_min_x + coords[0] as f32 * cell_step,
            params.root_min_y + coords[1] as f32 * cell_step,
            params.root_min_z + coords[2] as f32 * cell_step,
        ];
        let hi_raw = [
            lo_raw[0] + cell_step,
            lo_raw[1] + cell_step,
            lo_raw[2] + cell_step,
        ];
        let root_scale = params
            .root_min_x
            .abs()
            .max(params.root_min_y.abs().max(params.root_min_z.abs()))
            .max(params.root_size.abs());
        let box_scale = lo_raw[0]
            .abs()
            .max(lo_raw[1].abs().max(lo_raw[2].abs()))
            .max(hi_raw[0].abs().max(hi_raw[1].abs().max(hi_raw[2].abs())));
        let eps = wgsl_f32_ulp_margin(root_scale.max(box_scale));
        (
            [lo_raw[0] - eps, lo_raw[1] - eps, lo_raw[2] - eps],
            [hi_raw[0] + eps, hi_raw[1] + eps, hi_raw[2] + eps],
        )
    }

    #[test]
    fn wgsl_cell_bounds_encloses_f64_across_levels_0_to_16_on_large_root() {
        let roots = [
            ([-1_000.0_f64, -1_000.0, -1_000.0], 2_000.0_f64),
            ([99_000.0_f64, -50_000.0, 25_000.0], 2_000.0_f64),
        ];
        for (root_min, root_size) in roots {
            let params = super::GpuQueryUniforms {
                root_min_x: scx_algo::spatial::f64_to_f32_down(root_min[0]),
                root_min_y: scx_algo::spatial::f64_to_f32_down(root_min[1]),
                root_min_z: scx_algo::spatial::f64_to_f32_down(root_min[2]),
                root_size: scx_algo::spatial::f64_to_f32_up(root_size),
                max_r_eff: 1.0,
                band_margin: 0.0,
                site_count: 0,
                cell_count: 0,
                node_count: 0,
                analytic_count: 0,
                max_candidates: 0,
                pad0: 0,
            };
            for level in 0..=16_u32 {
                let n = 1_u32 << level;
                let max_c = n - 1;
                let mid = n / 2;
                let mid_m1 = mid.saturating_sub(1);
                let coords = [
                    (0, 0, 0),
                    (mid, mid, mid),
                    (mid_m1, mid, (mid + 1).min(max_c)),
                    (max_c, max_c, max_c),
                ];
                for (ix, iy, iz) in coords {
                    let key = OctreeCellKey::new(morton_encode_3d(ix, iy, iz), level);
                    let Some(exact) = key.bounds(root_min, root_size) else {
                        assert!(key.bounds(root_min, root_size).is_some());
                        continue;
                    };
                    let (gpu_lo, gpu_hi) = wgsl_cell_bounds(&params, key);
                    let exact_lo = [exact.min().x, exact.min().y, exact.min().z];
                    let exact_hi = [exact.max().x, exact.max().y, exact.max().z];
                    for axis in 0..3 {
                        assert!(
                            f64::from(gpu_lo[axis]) <= exact_lo[axis],
                            "root={root_min:?} level={level} ({ix},{iy},{iz}) axis={axis}: \
                             gpu_lo={} > exact_lo={}",
                            gpu_lo[axis],
                            exact_lo[axis]
                        );
                        assert!(
                            f64::from(gpu_hi[axis]) >= exact_hi[axis],
                            "root={root_min:?} level={level} ({ix},{iy},{iz}) axis={axis}: \
                             gpu_hi={} < exact_hi={}",
                            gpu_hi[axis],
                            exact_hi[axis]
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn gpu_storage_buffers_pack_pads_empty_buffers_with_sentinel() {
        let prim = FlatAnalyticSite {
            a: [0.0, 0.0, 0.0, 0.0],
            b: [0.0, 0.0, 1.0, 0.0],
            c: [0.0, 2.0, 2.0, 0.0],
            site_id: 0,
            entity_raw: 1,
            kind: AnalyticKind::Plane.as_raw(),
            role_and_flags: SiteRole::PrimarySupport.as_raw(),
        };
        let meta = SiteMeta {
            site_id: 0,
            entity_raw: 1,
            role: SiteRole::PrimarySupport.as_raw(),
            flags: 0,
            r_eff_min: 2.0,
            r_eff_max: 2.0,
            chord_margin: 0.0,
            group_id: 0,
        };
        let analytic_only = SpatialBandSnapshot {
            root_min: [-10.0, -10.0, -10.0],
            root_size: 20.0,
            max_r_eff: 2.0,
            nodes: Vec::new(),
            tris: Vec::new(),
            primitives: vec![prim],
            sites: vec![meta],
            active_band_boxes: vec![[-1.0, -1.0, -1.0, 1.0, 1.0, 1.0]],
        };
        let query = OracleQuery::default();
        let packed = GpuStorageBuffers::pack(&analytic_only, &[], &query, 1024);
        let uniforms = super::GpuQueryUniforms::from_le_bytes(packed.uniforms);

        assert_eq!(uniforms.node_count, 0);
        assert_eq!(uniforms.analytic_count, 1);
        assert_eq!(uniforms.site_count, 1);
        assert_eq!(uniforms.cell_count, 0);
        assert_eq!(packed.dispatch_workgroups_x, 0);

        // Empty storage buffers are padded with one zero sentinel element (`>= stride_bytes`).
        assert_eq!(packed.bvh_nodes.len(), GPU_BUFFER_SPECS[1].stride_bytes);
        assert!(packed.bvh_nodes.iter().all(|&b| b == 0));
        assert_eq!(packed.proxy_tris.len(), GPU_BUFFER_SPECS[3].stride_bytes);
        assert!(packed.proxy_tris.iter().all(|&b| b == 0));
        assert_eq!(packed.active_cells.len(), GPU_BUFFER_SPECS[5].stride_bytes);
        assert!(packed.active_cells.iter().all(|&b| b == 0));

        // Also check empty analytic + empty sites case.
        let empty_snap = SpatialBandSnapshot {
            root_min: [0.0, 0.0, 0.0],
            root_size: 10.0,
            max_r_eff: 1.0,
            nodes: Vec::new(),
            tris: Vec::new(),
            primitives: Vec::new(),
            sites: Vec::new(),
            active_band_boxes: Vec::new(),
        };
        let packed_empty = GpuStorageBuffers::pack(&empty_snap, &[], &query, 64);
        let u_empty = super::GpuQueryUniforms::from_le_bytes(packed_empty.uniforms);
        assert_eq!(u_empty.analytic_count, 0);
        assert_eq!(u_empty.site_count, 0);
        assert_eq!(
            packed_empty.analytic_sites.len(),
            GPU_BUFFER_SPECS[2].stride_bytes
        );
        assert!(packed_empty.analytic_sites.iter().all(|&b| b == 0));
        assert_eq!(
            packed_empty.site_meta.len(),
            GPU_BUFFER_SPECS[4].stride_bytes
        );
        assert!(packed_empty.site_meta.iter().all(|&b| b == 0));
    }

    fn v3_sub(a: [f32; 3], b: [f32; 3]) -> [f32; 3] {
        [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
    }

    fn v3_add(a: [f32; 3], b: [f32; 3]) -> [f32; 3] {
        [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
    }

    fn v3_scale(a: [f32; 3], s: f32) -> [f32; 3] {
        [a[0] * s, a[1] * s, a[2] * s]
    }

    fn v3_dot(a: [f32; 3], b: [f32; 3]) -> f32 {
        a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
    }

    fn v3_len(a: [f32; 3]) -> f32 {
        v3_dot(a, a).sqrt()
    }

    fn wgsl_box_to_box_min_dist(
        a_lo: [f32; 3],
        a_hi: [f32; 3],
        b_lo: [f32; 3],
        b_hi: [f32; 3],
    ) -> f32 {
        let dx = (b_lo[0] - a_hi[0]).max(a_lo[0] - b_hi[0]).max(0.0_f32);
        let dy = (b_lo[1] - a_hi[1]).max(a_lo[1] - b_hi[1]).max(0.0_f32);
        let dz = (b_lo[2] - a_hi[2]).max(a_lo[2] - b_hi[2]).max(0.0_f32);
        v3_len([dx, dy, dz])
    }

    fn wgsl_analytic_lower_bound(
        center: [f32; 3],
        radius_bound: f32,
        site: &FlatAnalyticSite,
    ) -> f32 {
        let scale = center[0]
            .abs()
            .max(center[1].abs().max(center[2].abs()))
            .max(
                site.a[0]
                    .abs()
                    .max(site.a[1].abs().max(site.a[2].abs()))
                    .max(site.b[0].abs().max(site.b[1].abs().max(site.b[2].abs()))),
            );
        let eps = wgsl_f32_ulp_margin(scale) + site.c[0].max(0.0_f32);
        let sa = [site.a[0], site.a[1], site.a[2]];
        let sb = [site.b[0], site.b[1], site.b[2]];
        match site.kind {
            0 => {
                let d = v3_dot(v3_sub(center, sa), sb).abs();
                (d - radius_bound - eps).max(0.0_f32)
            }
            1 => {
                let v = v3_sub(center, sa);
                let perp = v3_sub(v, v3_scale(sb, v3_dot(v, sb)));
                let d = (v3_len(perp) - site.a[3]).abs();
                (d - radius_bound - eps).max(0.0_f32)
            }
            3 => {
                let d = (v3_len(v3_sub(center, sa)) - site.a[3]).abs();
                (d - radius_bound - eps).max(0.0_f32)
            }
            4 => {
                let v = v3_sub(center, sa);
                let axial = v3_dot(v, sb);
                let radial = v3_len(v3_sub(v, v3_scale(sb, axial)));
                let qx = radial - site.a[3];
                let d = ((qx * qx + axial * axial).sqrt() - site.b[3]).abs();
                (d - radius_bound - eps).max(0.0_f32)
            }
            5 => {
                let ab = v3_sub(sb, sa);
                let denom = v3_dot(ab, ab).max(1.0e-12_f32);
                let t = (v3_dot(v3_sub(center, sa), ab) / denom).clamp(0.0_f32, 1.0_f32);
                let d = v3_len(v3_sub(center, v3_add(sa, v3_scale(ab, t))));
                (d - radius_bound - eps).max(0.0_f32)
            }
            _ => 0.0_f32,
        }
    }

    /// Pure-Rust `f32` mirror of `broadphase_wavefront` in `broadphase.wgsl`.
    fn run_wgsl_f32_mirror(
        snapshot: &SpatialBandSnapshot,
        active_cells: &[OctreeCellKey],
        query: &OracleQuery,
        max_candidates: u32,
    ) -> (
        Vec<scx_algo::spatial::CandidateSitePair>,
        GpuCandidateCounter,
    ) {
        const BVH_LEAF_MASK: u32 = 0x8000_0000;
        const ROLE_PRIMARY_SUPPORT: u32 = 0;
        const ROLE_SMOOTH_CONT: u32 = 1;
        const ROLE_EXEMPT_END_FACE: u32 = 3;
        const GROUP_NONE: u32 = u32::MAX;
        const MAX_ACTIVE_SITES: usize = 32;
        const MAX_BVH_STACK: usize = 64;

        let packed = GpuStorageBuffers::pack(snapshot, active_cells, query, max_candidates);
        let params = super::GpuQueryUniforms::from_le_bytes(packed.uniforms);
        let mut counter = GpuCandidateCounter::default();
        let mut out_candidates = Vec::new();

        for idx in 0..(params.cell_count as usize) {
            let Some(&cell) = active_cells.get(idx) else {
                break;
            };
            let (lo, hi) = wgsl_cell_bounds(&params, cell);
            let center = [
                0.5_f32 * (lo[0] + hi[0]),
                0.5_f32 * (lo[1] + hi[1]),
                0.5_f32 * (lo[2] + hi[2]),
            ];
            let half_ext = 0.5_f32 * (hi[0] - lo[0]).max((hi[1] - lo[1]).max(hi[2] - lo[2]));
            let diag_rad = half_ext * 1.732_051_f32;
            let root_scale = params
                .root_min_x
                .abs()
                .max(params.root_min_y.abs().max(params.root_min_z.abs()))
                .max(params.root_size.abs());
            let cell_scale = center[0]
                .abs()
                .max(center[1].abs().max(center[2].abs()))
                .max(root_scale);
            let cell_ulp = wgsl_f32_ulp_margin(cell_scale);

            let mut active_ids = [0_u32; MAX_ACTIVE_SITES];
            let mut active_len: usize = 0;

            for i in 0..(params.analytic_count as usize) {
                let Some(s) = snapshot.primitives.get(i) else {
                    break;
                };
                let Some(smeta) = snapshot.sites.get(s.site_id as usize) else {
                    continue;
                };
                if smeta.role == ROLE_EXEMPT_END_FACE {
                    continue;
                }
                let reach = smeta.r_eff_max.max(params.max_r_eff)
                    + smeta.chord_margin.max(0.0_f32)
                    + params.band_margin
                    + cell_ulp;
                let lb = wgsl_analytic_lower_bound(center, diag_rad, s);
                if lb <= reach {
                    let seen = active_ids
                        .get(..active_len)
                        .is_some_and(|sl| sl.contains(&s.site_id));
                    if !seen {
                        if let Some(slot) = active_ids.get_mut(active_len) {
                            *slot = s.site_id;
                            active_len += 1;
                        } else {
                            counter.site_overflow = 1;
                        }
                    }
                }
            }

            if params.node_count > 0 {
                let mut stack = [0_u32; MAX_BVH_STACK];
                let mut sp: usize = 1;
                let bvh_reach =
                    params.max_r_eff + params.band_margin + diag_rad + cell_ulp + 1.0e-3_f32;
                while sp > 0 {
                    sp -= 1;
                    let Some(&ni) = stack.get(sp) else {
                        break;
                    };
                    let Some(node) = snapshot.nodes.get(ni as usize) else {
                        continue;
                    };
                    let nmin = node.min;
                    let nmax = node.max;
                    let nscale = nmin[0]
                        .abs()
                        .max(nmin[1].abs().max(nmin[2].abs()))
                        .max(nmax[0].abs().max(nmax[1].abs().max(nmax[2].abs())));
                    let dist = wgsl_box_to_box_min_dist(lo, hi, nmin, nmax);
                    if dist > bvh_reach + wgsl_f32_ulp_margin(nscale) {
                        continue;
                    }
                    if (node.count_or_right & BVH_LEAF_MASK) != 0 {
                        let first = node.left_or_first as usize;
                        let cnt = (node.count_or_right & !BVH_LEAF_MASK) as usize;
                        for t in 0..cnt {
                            let Some(tri) = snapshot.tris.get(first + t) else {
                                break;
                            };
                            let Some(tmeta) = snapshot.sites.get(tri.site_id as usize) else {
                                continue;
                            };
                            if tmeta.role == ROLE_EXEMPT_END_FACE {
                                continue;
                            }
                            let seen = active_ids
                                .get(..active_len)
                                .is_some_and(|sl| sl.contains(&tri.site_id));
                            if !seen {
                                if let Some(slot) = active_ids.get_mut(active_len) {
                                    *slot = tri.site_id;
                                    active_len += 1;
                                } else {
                                    counter.site_overflow = 1;
                                }
                            }
                        }
                    } else if sp + 2 <= MAX_BVH_STACK {
                        if let Some(slot0) = stack.get_mut(sp) {
                            *slot0 = node.left_or_first;
                        }
                        if let Some(slot1) = stack.get_mut(sp + 1) {
                            *slot1 = node.count_or_right;
                        }
                        sp += 2;
                    } else {
                        counter.stack_overflow = 1;
                    }
                }
            }

            for i in 0..active_len {
                let Some(&sa) = active_ids.get(i) else {
                    break;
                };
                let Some(ma) = snapshot.sites.get(sa as usize) else {
                    continue;
                };
                if ma.role == ROLE_EXEMPT_END_FACE {
                    continue;
                }
                for j in (i + 1)..active_len {
                    let Some(&sb) = active_ids.get(j) else {
                        break;
                    };
                    let Some(mb) = snapshot.sites.get(sb as usize) else {
                        continue;
                    };
                    if mb.role == ROLE_EXEMPT_END_FACE {
                        continue;
                    }
                    let a_support = ma.role == ROLE_PRIMARY_SUPPORT || ma.role == ROLE_SMOOTH_CONT;
                    let b_support = mb.role == ROLE_PRIMARY_SUPPORT || mb.role == ROLE_SMOOTH_CONT;
                    if !a_support && !b_support {
                        continue;
                    }
                    if a_support
                        && b_support
                        && ma.group_id != GROUP_NONE
                        && ma.group_id == mb.group_id
                    {
                        continue;
                    }
                    let slot = counter.count;
                    counter.count = counter.count.saturating_add(1);
                    if slot < params.max_candidates {
                        out_candidates.push(scx_algo::spatial::CandidateSitePair {
                            site_a: sa.min(sb),
                            site_b: sa.max(sb),
                            morton_lo: cell.morton_lo,
                            morton_hi: cell.morton_hi,
                            box_center: center,
                            half_extent: half_ext,
                        });
                    } else {
                        counter.candidate_overflow = 1;
                    }
                }
            }
        }

        scx_algo::spatial::canonicalize_candidates(&mut out_candidates);
        (out_candidates, counter)
    }

    #[test]
    fn wgsl_f32_mirror_is_conservative_superset_of_cpu_oracle() {
        use scx_algo::spatial::{CpuSpatialOracle, SpatialSiteOracle};
        use std::collections::BTreeSet;

        // Scene placed far from origin (`(10000, -5000, 2500)`) with:
        // - Site 0 & 1: PrimarySupport planes in the SAME group (must not pair with each other)
        // - Site 2: ExemptEndFace plane cutting through the blend band (must NEVER appear)
        // - Site 3: ForeignObstacle cylinder within reach
        // - Site 4: ForeignObstacle spline/NURBS proxy triangle inside the flat BVH
        // - Site 5: Far ForeignObstacle sphere outside reach (pruned at leaf level)
        let ox = 10_000.0_f32;
        let oy = -5_000.0_f32;
        let oz = 2_500.0_f32;

        let sites = vec![
            SiteMeta {
                site_id: 0,
                entity_raw: 100,
                role: SiteRole::PrimarySupport.as_raw(),
                flags: 0,
                r_eff_min: 2.0,
                r_eff_max: 2.0,
                chord_margin: 0.0,
                group_id: 0,
            },
            SiteMeta {
                site_id: 1,
                entity_raw: 101,
                role: SiteRole::PrimarySupport.as_raw(),
                flags: 0,
                r_eff_min: 2.0,
                r_eff_max: 2.0,
                chord_margin: 0.0,
                group_id: 0,
            },
            SiteMeta {
                site_id: 2,
                entity_raw: 102,
                role: SiteRole::ExemptEndFace.as_raw(),
                flags: 0,
                r_eff_min: 0.0,
                r_eff_max: 0.0,
                chord_margin: 0.0,
                group_id: u32::MAX,
            },
            SiteMeta {
                site_id: 3,
                entity_raw: 103,
                role: SiteRole::ForeignObstacle.as_raw(),
                flags: 0,
                r_eff_min: 0.0,
                r_eff_max: 0.0,
                chord_margin: 0.0,
                group_id: u32::MAX,
            },
            SiteMeta {
                site_id: 4,
                entity_raw: 104,
                role: SiteRole::ForeignObstacle.as_raw(),
                flags: 0,
                r_eff_min: 0.0,
                r_eff_max: 0.0,
                chord_margin: 5.0e-4,
                group_id: u32::MAX,
            },
            SiteMeta {
                site_id: 5,
                entity_raw: 105,
                role: SiteRole::ForeignObstacle.as_raw(),
                flags: 0,
                r_eff_min: 0.0,
                r_eff_max: 0.0,
                chord_margin: 0.0,
                group_id: u32::MAX,
            },
        ];

        let primitives = vec![
            // Site 0: horizontal plane z = oz
            FlatAnalyticSite {
                a: [ox, oy, oz, 0.0],
                b: [0.0, 0.0, 1.0, 0.0],
                c: [0.0, 2.0, 2.0, 0.0],
                site_id: 0,
                entity_raw: 100,
                kind: AnalyticKind::Plane.as_raw(),
                role_and_flags: SiteRole::PrimarySupport.as_raw(),
            },
            // Site 1: vertical plane y = oy
            FlatAnalyticSite {
                a: [ox, oy, oz, 0.0],
                b: [0.0, 1.0, 0.0, 0.0],
                c: [0.0, 2.0, 2.0, 0.0],
                site_id: 1,
                entity_raw: 101,
                kind: AnalyticKind::Plane.as_raw(),
                role_and_flags: SiteRole::PrimarySupport.as_raw(),
            },
            // Site 2: exempt end plane x = ox
            FlatAnalyticSite {
                a: [ox, oy, oz, 0.0],
                b: [1.0, 0.0, 0.0, 0.0],
                c: [0.0, 0.0, 0.0, 0.0],
                site_id: 2,
                entity_raw: 102,
                kind: AnalyticKind::Plane.as_raw(),
                role_and_flags: SiteRole::ExemptEndFace.as_raw(),
            },
            // Site 3: foreign cylinder at (ox + 1, oy + 2.5) radius 1.5 (reaches y = oy + 1)
            FlatAnalyticSite {
                a: [ox + 1.0, oy + 2.5, oz, 1.5],
                b: [0.0, 0.0, 1.0, 0.0],
                c: [0.0, 0.0, 0.0, 0.0],
                site_id: 3,
                entity_raw: 103,
                kind: AnalyticKind::Cylinder.as_raw(),
                role_and_flags: SiteRole::ForeignObstacle.as_raw(),
            },
            // Site 5: far foreign sphere outside active band
            FlatAnalyticSite {
                a: [ox + 35.0, oy + 35.0, oz + 35.0, 1.0],
                b: [0.0, 0.0, 0.0, 0.0],
                c: [0.0, 0.0, 0.0, 0.0],
                site_id: 5,
                entity_raw: 105,
                kind: AnalyticKind::Sphere.as_raw(),
                role_and_flags: SiteRole::ForeignObstacle.as_raw(),
            },
        ];

        // Site 4: NURBS/spline proxy triangles in the flat BVH near the blend band.
        let mut tris = vec![
            FlatProxyTri {
                v0: [ox - 1.0, oy + 1.0, oz + 0.5],
                site_id: 4,
                v1: [ox + 3.0, oy + 1.0, oz + 0.5],
                entity_raw: 104,
                v2: [ox + 1.0, oy + 1.5, oz + 1.5],
                chord_margin: 5.0e-4,
            },
            FlatProxyTri {
                v0: [ox - 1.0, oy + 1.0, oz + 0.5],
                site_id: 4,
                v1: [ox + 1.0, oy + 1.5, oz + 1.5],
                entity_raw: 104,
                v2: [ox - 1.0, oy + 1.5, oz + 1.5],
                chord_margin: 5.0e-4,
            },
        ];
        let mut budget = Budget::new(500_000);
        let stop = Stop::new();
        let nodes_res = build_flat_bvh(&mut tris, &mut budget, &stop);
        assert!(nodes_res.is_ok(), "flat BVH build must succeed");
        let Ok(nodes) = nodes_res else {
            return;
        };

        let snapshot = SpatialBandSnapshot {
            root_min: [
                f64::from(ox) - 20.0,
                f64::from(oy) - 20.0,
                f64::from(oz) - 20.0,
            ],
            root_size: 64.0,
            max_r_eff: 2.0,
            nodes,
            tris,
            primitives,
            sites,
            active_band_boxes: vec![[ox - 3.0, oy - 3.0, oz - 3.0, ox + 5.0, oy + 5.0, oz + 5.0]],
        };

        let query = OracleQuery {
            max_depth: 3,
            min_cell_size: 1.0,
            active_band_margin: 0.25,
            max_frontier_cells: 65_536,
        };
        let cpu_res = CpuSpatialOracle.query_candidates(&snapshot, &query, &mut budget, &stop);
        assert!(cpu_res.is_ok(), "CpuSpatialOracle must succeed");
        let Ok(cpu_pairs) = cpu_res else {
            return;
        };
        assert!(
            !cpu_pairs.is_empty(),
            "CPU oracle must emit obstacle candidates"
        );

        // Run the WGSL f32 mirror over the exact leaf cells at depth 3 (all octree cells that
        // overlap the active band at depth 3, matching a host-driven GPU wavefront).
        let leaf_cells: Vec<OctreeCellKey> = cpu_pairs
            .iter()
            .map(|p| OctreeCellKey {
                morton_lo: p.morton_lo,
                morton_hi: p.morton_hi,
                level: query.max_depth,
                flags: 0,
            })
            .collect();
        let (gpu_pairs, counter) = run_wgsl_f32_mirror(&snapshot, &leaf_cells, &query, 100_000);
        assert!(
            !counter.has_overflow(),
            "WGSL f32 mirror must not overflow on test scene: {counter:?}"
        );

        let cpu_site_pairs: BTreeSet<(u32, u32)> =
            cpu_pairs.iter().map(|p| (p.site_a, p.site_b)).collect();
        let gpu_site_pairs: BTreeSet<(u32, u32)> =
            gpu_pairs.iter().map(|p| (p.site_a, p.site_b)).collect();

        // Exempt end face (site 2) and same-group supports (0, 1) must NEVER be emitted.
        for &(a, b) in cpu_site_pairs.iter().chain(gpu_site_pairs.iter()) {
            assert_ne!(a, 2, "ExemptEndFace site 2 must never appear in candidates");
            assert_ne!(b, 2, "ExemptEndFace site 2 must never appear in candidates");
            assert_ne!(
                (a, b),
                (0, 1),
                "same-group support pair (0, 1) must be skipped"
            );
            assert_ne!(a, 5, "far sphere site 5 must be pruned");
            assert_ne!(b, 5, "far sphere site 5 must be pruned");
        }

        // Both analytic cylinder obstacle (site 3) and BVH spline proxy obstacle (site 4) must be found.
        assert!(
            cpu_site_pairs.contains(&(0, 3)) && gpu_site_pairs.contains(&(0, 3)),
            "both CPU and WGSL mirror must detect analytic foreign cylinder (0, 3)"
        );
        assert!(
            cpu_site_pairs.contains(&(0, 4)) && gpu_site_pairs.contains(&(0, 4)),
            "both CPU and WGSL mirror must detect BVH spline proxy obstacle (0, 4)"
        );

        // Exact cell-level conservative superset: every `(site_a, site_b, morton)` emitted by CPU
        // must also be emitted by the WGSL f32 shader mirror.
        let gpu_cell_pairs: BTreeSet<(u32, u32, u64)> = gpu_pairs
            .iter()
            .map(|p| (p.site_a, p.site_b, p.morton()))
            .collect();
        for p in &cpu_pairs {
            assert!(
                gpu_cell_pairs.contains(&(p.site_a, p.site_b, p.morton())),
                "WGSL f32 mirror missed CPU candidate pair ({}, {}) at morton={}",
                p.site_a,
                p.site_b,
                p.morton()
            );
        }

        // `try_pack` accepts the valid snapshot and rejects malformed/cyclic BVHs.
        assert!(GpuStorageBuffers::try_pack(&snapshot, &leaf_cells, &query, 100_000).is_ok());
        let mut cyclic = snapshot.clone();
        cyclic.nodes = vec![super::FlatBvhNode {
            min: [0.0, 0.0, 0.0],
            left_or_first: 0,
            max: [1.0, 1.0, 1.0],
            count_or_right: 0,
        }];
        assert_eq!(
            GpuStorageBuffers::try_pack(&cyclic, &leaf_cells, &query, 100_000),
            Err(super::SpatialError::InvalidSnapshot)
        );
        let mut no_tree = snapshot;
        no_tree.nodes.clear();
        assert_eq!(
            GpuStorageBuffers::try_pack(&no_tree, &leaf_cells, &query, 100_000),
            Err(super::SpatialError::InvalidSnapshot)
        );
    }
}
