// Written for solidcorex. Apache-2.0.
//! Flat, 16-byte-aligned `#[repr(C)]` Structure-of-Arrays (`SoA`) snapshot types for
//! narrow-band spatial queries.
//!
//! Every record is pure Rust with no pointer trees, no trait objects, and no `unsafe`:
//! indices are `u32` offsets into contiguous `Vec` buffers and every struct is aligned
//! and padded to a multiple of 16 bytes so a future GPU oracle crate can upload the
//! exact same byte layout to WGSL/SPIR-V/Metal storage buffers without refactoring.

use scx_num::{extent3d::Extent3d, vector3d::Point3};

/// Classification role of a site inside a narrow-band spatial snapshot.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(u32)]
pub enum SiteRole {
    /// Initial left or right support face incident to a selected edge.
    PrimarySupport = 0,
    /// Adjacent face reachable across a smooth ($G^1$) unselected seam.
    SmoothContinuation = 1,
    /// Unselected sharp edge acting as a 1D Mode B hold-line barrier.
    HoldLineEdge = 2,
    /// Unselected face incident to a terminal corner/end-cap, exempt from
    /// interior empty-sphere gouge pruning inside the corner setback zone.
    ExemptEndFace = 3,
    /// Non-incident boss, opposite pocket wall, or distant obstacle face.
    ForeignObstacle = 4,
}

impl SiteRole {
    /// Decode a raw `u32` role tag stored in a flat snapshot record.
    #[must_use]
    pub const fn from_raw(raw: u32) -> Option<Self> {
        match raw {
            0 => Some(Self::PrimarySupport),
            1 => Some(Self::SmoothContinuation),
            2 => Some(Self::HoldLineEdge),
            3 => Some(Self::ExemptEndFace),
            4 => Some(Self::ForeignObstacle),
            _ => None,
        }
    }

    /// Encode this role as its raw `u32` tag.
    #[must_use]
    pub const fn as_raw(self) -> u32 {
        self as u32
    }
}

/// Bit flag in [`SiteMeta::flags`] / [`FlatAnalyticSite::role_and_flags`]:
/// indicates negative (concave) support orientation when set.
pub const SITE_FLAG_CONCAVE: u32 = 1 << 16;

/// Bit flag in [`SiteMeta::flags`] / [`FlatAnalyticSite::role_and_flags`]:
/// indicates a 1D curve/edge site (hold-line barrier) when set.
pub const SITE_FLAG_EDGE_1D: u32 = 1 << 17;

/// Bit flag in [`SiteMeta::flags`] / [`FlatAnalyticSite::role_and_flags`]:
/// indicates the site carries chord-inflated proxy triangles in the flat BVH.
pub const SITE_FLAG_HAS_PROXY_TRIS: u32 = 1 << 18;

/// Bit mask for the leaf marker in [`FlatBvhNode::count_or_right`].
pub const BVH_LEAF_MASK: u32 = 0x8000_0000;

/// Analytic geometry kind stored in [`FlatAnalyticSite::kind`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(u32)]
pub enum AnalyticKind {
    /// Plane: `a = [ox, oy, oz, 0]`, `b = [nx, ny, nz, 0]` (unit normal).
    Plane = 0,
    /// Cylinder: `a = [ox, oy, oz, radius]`, `b = [ax, ay, az, 0]` (unit axis).
    Cylinder = 1,
    /// Cone: `a = [apex_x, apex_y, apex_z, sin_half]`, `b = [ax, ay, az, cos_half]`.
    Cone = 2,
    /// Sphere: `a = [cx, cy, cz, radius]`.
    Sphere = 3,
    /// Torus: `a = [cx, cy, cz, major_r]`, `b = [ax, ay, az, minor_r]`.
    Torus = 4,
    /// 1D straight edge segment: `a = [p0x, p0y, p0z, 0]`, `b = [p1x, p1y, p1z, 0]`.
    LineSeg = 5,
    /// 1D circular arc / full circle: `a = [cx, cy, cz, radius]`, `b = [ax, ay, az, 0]`,
    /// `c = [chord_margin, 0, 0, 0]`.
    ArcSeg = 6,
}

impl AnalyticKind {
    /// Decode a raw `u32` analytic kind tag.
    #[must_use]
    pub const fn from_raw(raw: u32) -> Option<Self> {
        match raw {
            0 => Some(Self::Plane),
            1 => Some(Self::Cylinder),
            2 => Some(Self::Cone),
            3 => Some(Self::Sphere),
            4 => Some(Self::Torus),
            5 => Some(Self::LineSeg),
            6 => Some(Self::ArcSeg),
            _ => None,
        }
    }

    /// Encode this analytic kind as its raw `u32` tag.
    #[must_use]
    pub const fn as_raw(self) -> u32 {
        self as u32
    }
}

/// Flat 32-byte, 16-byte-aligned BVH node for contiguous index-buffer traversal.
///
/// When `count_or_right & BVH_LEAF_MASK != 0`, this node is a leaf covering
/// `left_or_first .. left_or_first + (count_or_right & !BVH_LEAF_MASK)` in
/// [`SpatialBandSnapshot::tris`]. Otherwise it is an internal node with children
/// `left_or_first` and `count_or_right` in [`SpatialBandSnapshot::nodes`].
#[derive(Debug, Clone, Copy, PartialEq)]
#[repr(C, align(16))]
pub struct FlatBvhNode {
    /// Minimum corner of the node AABB (rounded outward to `f32`).
    pub min: [f32; 3],
    /// First triangle index (leaf) or left child node index (internal).
    pub left_or_first: u32,
    /// Maximum corner of the node AABB (rounded outward to `f32`).
    pub max: [f32; 3],
    /// High bit set + triangle count (leaf), or right child node index (internal).
    pub count_or_right: u32,
}

impl FlatBvhNode {
    /// Whether this node is a leaf.
    #[must_use]
    pub const fn is_leaf(&self) -> bool {
        (self.count_or_right & BVH_LEAF_MASK) != 0
    }

    /// Leaf triangle range `(first, count)` if this is a leaf.
    #[must_use]
    pub const fn leaf_range(&self) -> Option<(u32, u32)> {
        if self.is_leaf() {
            Some((self.left_or_first, self.count_or_right & !BVH_LEAF_MASK))
        } else {
            None
        }
    }

    /// Internal child indices `(left, right)` if this is an internal node.
    #[must_use]
    pub const fn children(&self) -> Option<(u32, u32)> {
        if self.is_leaf() {
            None
        } else {
            Some((self.left_or_first, self.count_or_right))
        }
    }

    /// Pack into 32 little-endian bytes matching the `#[repr(C)]` GPU layout.
    #[must_use]
    pub fn to_le_bytes(&self) -> [u8; 32] {
        let mut out = [0u8; 32];
        write_f32(&mut out, 0, self.min[0]);
        write_f32(&mut out, 4, self.min[1]);
        write_f32(&mut out, 8, self.min[2]);
        write_u32(&mut out, 12, self.left_or_first);
        write_f32(&mut out, 16, self.max[0]);
        write_f32(&mut out, 20, self.max[1]);
        write_f32(&mut out, 24, self.max[2]);
        write_u32(&mut out, 28, self.count_or_right);
        out
    }
}

/// Flat 64-byte, 16-byte-aligned analytic primitive or 1D edge site record.
#[derive(Debug, Clone, Copy, PartialEq)]
#[repr(C, align(16))]
pub struct FlatAnalyticSite {
    /// First parameter block (origin/center/p0 + scalar parameter 0).
    pub a: [f32; 4],
    /// Second parameter block (normal/axis/p1 + scalar parameter 1).
    pub b: [f32; 4],
    /// Third parameter block (`[margin, r_eff_min, r_eff_max, extra]`).
    pub c: [f32; 4],
    /// Dense snapshot site index (`0..sites.len()`).
    pub site_id: u32,
    /// Caller's raw entity ID (e.g., `FaceId` or `EdgeId` index) for canonical ordering.
    pub entity_raw: u32,
    /// Raw [`AnalyticKind`] tag.
    pub kind: u32,
    /// Low 16 bits: [`SiteRole`] tag; upper 16 bits: `SITE_FLAG_*` bits.
    pub role_and_flags: u32,
}

impl FlatAnalyticSite {
    /// Decode the analytic kind tag.
    #[must_use]
    pub const fn analytic_kind(&self) -> Option<AnalyticKind> {
        AnalyticKind::from_raw(self.kind)
    }

    /// Decode the site role from the low 16 bits of `role_and_flags`.
    #[must_use]
    pub const fn role(&self) -> Option<SiteRole> {
        SiteRole::from_raw(self.role_and_flags & 0xFFFF)
    }

    /// Pack into 64 little-endian bytes matching the `#[repr(C)]` GPU layout.
    #[must_use]
    pub fn to_le_bytes(&self) -> [u8; 64] {
        let mut out = [0u8; 64];
        for (i, &v) in self.a.iter().enumerate() {
            write_f32(&mut out, i * 4, v);
        }
        for (i, &v) in self.b.iter().enumerate() {
            write_f32(&mut out, 16 + i * 4, v);
        }
        for (i, &v) in self.c.iter().enumerate() {
            write_f32(&mut out, 32 + i * 4, v);
        }
        write_u32(&mut out, 48, self.site_id);
        write_u32(&mut out, 52, self.entity_raw);
        write_u32(&mut out, 56, self.kind);
        write_u32(&mut out, 60, self.role_and_flags);
        out
    }
}

/// Flat 48-byte, 16-byte-aligned chord-bounded proxy triangle for `Surface::Nurbs` and
/// `Surface::Procedural` faces (ADR-01).
#[derive(Debug, Clone, Copy, PartialEq)]
#[repr(C, align(16))]
pub struct FlatProxyTri {
    /// First triangle vertex.
    pub v0: [f32; 3],
    /// Dense snapshot site index (`0..sites.len()`).
    pub site_id: u32,
    /// Second triangle vertex.
    pub v1: [f32; 3],
    /// Caller's raw entity ID (`FaceId` index) for tie-breaking.
    pub entity_raw: u32,
    /// Third triangle vertex.
    pub v2: [f32; 3],
    /// Rigorous non-negative chord + `f32` rounding inflation `delta + eps_f32`.
    pub chord_margin: f32,
}

impl FlatProxyTri {
    /// Axis-aligned bounding box of the triangle, inflated by `chord_margin` in `f64`.
    #[must_use]
    pub fn inflated_bounds(&self) -> ([f32; 3], [f32; 3]) {
        let m = f64::from(self.chord_margin.max(0.0));
        let [a0, a1, a2] = self.v0;
        let [b0, b1, b2] = self.v1;
        let [c0, c1, c2] = self.v2;
        let axis_minmax = |x: f32, y: f32, z: f32| {
            let (fx, fy, fz) = (f64::from(x), f64::from(y), f64::from(z));
            (
                f64_to_f32_down(fx.min(fy).min(fz) - m),
                f64_to_f32_up(fx.max(fy).max(fz) + m),
            )
        };
        let (lx, hx) = axis_minmax(a0, b0, c0);
        let (ly, hy) = axis_minmax(a1, b1, c1);
        let (lz, hz) = axis_minmax(a2, b2, c2);
        ([lx, ly, lz], [hx, hy, hz])
    }

    /// Pack into 48 little-endian bytes matching the `#[repr(C)]` GPU layout.
    #[must_use]
    pub fn to_le_bytes(&self) -> [u8; 48] {
        let mut out = [0u8; 48];
        write_f32(&mut out, 0, self.v0[0]);
        write_f32(&mut out, 4, self.v0[1]);
        write_f32(&mut out, 8, self.v0[2]);
        write_u32(&mut out, 12, self.site_id);
        write_f32(&mut out, 16, self.v1[0]);
        write_f32(&mut out, 20, self.v1[1]);
        write_f32(&mut out, 24, self.v1[2]);
        write_u32(&mut out, 28, self.entity_raw);
        write_f32(&mut out, 32, self.v2[0]);
        write_f32(&mut out, 36, self.v2[1]);
        write_f32(&mut out, 40, self.v2[2]);
        write_f32(&mut out, 44, self.chord_margin);
        out
    }
}

/// Flat 32-byte, 16-byte-aligned per-site metadata table entry.
#[derive(Debug, Clone, Copy, PartialEq)]
#[repr(C, align(16))]
pub struct SiteMeta {
    /// Dense site index (`0..sites.len()`).
    pub site_id: u32,
    /// Caller's raw entity ID (`FaceId` or `EdgeId` index).
    pub entity_raw: u32,
    /// Raw [`SiteRole`] tag.
    pub role: u32,
    /// `SITE_FLAG_*` bits.
    pub flags: u32,
    /// Minimum effective footprint radius `R_eff` along this site's chain (or 0 for obstacles/edges).
    pub r_eff_min: f32,
    /// Maximum effective footprint radius `R_eff` along this site's chain (including $G^2$ flare).
    pub r_eff_max: f32,
    /// Additional conservative surface/chord margin for this site.
    pub chord_margin: f32,
    /// Logical support-group identifier (primary support + its smooth $G^1$ continuations share one group).
    pub group_id: u32,
}

impl SiteMeta {
    /// Decode the site role.
    #[must_use]
    pub const fn site_role(&self) -> Option<SiteRole> {
        SiteRole::from_raw(self.role)
    }

    /// Pack into 32 little-endian bytes matching the `#[repr(C)]` GPU layout.
    #[must_use]
    pub fn to_le_bytes(&self) -> [u8; 32] {
        let mut out = [0u8; 32];
        write_u32(&mut out, 0, self.site_id);
        write_u32(&mut out, 4, self.entity_raw);
        write_u32(&mut out, 8, self.role);
        write_u32(&mut out, 12, self.flags);
        write_f32(&mut out, 16, self.r_eff_min);
        write_f32(&mut out, 20, self.r_eff_max);
        write_f32(&mut out, 24, self.chord_margin);
        write_u32(&mut out, 28, self.group_id);
        out
    }
}

/// Flat 16-byte, 16-byte-aligned level-order octree cell key.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(C, align(16))]
pub struct OctreeCellKey {
    /// Low 32 bits of the 3D Morton (Z-order) index at `level`.
    pub morton_lo: u32,
    /// High 32 bits of the 3D Morton (Z-order) index at `level`.
    pub morton_hi: u32,
    /// Octree subdivision depth (`0` = root).
    pub level: u32,
    /// Auxiliary flags (reserved for GPU ping-pong compaction).
    pub flags: u32,
}

impl OctreeCellKey {
    /// Construct a cell key from a 64-bit Morton code and level.
    #[must_use]
    pub const fn new(morton: u64, level: u32) -> Self {
        Self {
            morton_lo: (morton & 0xFFFF_FFFF) as u32,
            morton_hi: (morton >> 32) as u32,
            level,
            flags: 0,
        }
    }

    /// Construct a cell key from grid coordinates `(ix, iy, iz)` at `level`.
    #[must_use]
    pub const fn from_coords(ix: u32, iy: u32, iz: u32, level: u32) -> Self {
        Self::new(morton_encode_3d(ix, iy, iz), level)
    }

    /// Full 64-bit Morton code.
    #[must_use]
    pub const fn morton(&self) -> u64 {
        (self.morton_lo as u64) | ((self.morton_hi as u64) << 32)
    }

    /// Decode `(ix, iy, iz)` coordinates at `self.level`.
    #[must_use]
    pub const fn coords(&self) -> [u32; 3] {
        morton_decode_3d(self.morton())
    }

    /// Compute the 8 children of this cell at `self.level + 1`.
    #[must_use]
    pub const fn children(&self) -> [Self; 8] {
        let base = self.morton() << 3;
        let next = self.level + 1;
        [
            Self::new(base, next),
            Self::new(base | 1, next),
            Self::new(base | 2, next),
            Self::new(base | 3, next),
            Self::new(base | 4, next),
            Self::new(base | 5, next),
            Self::new(base | 6, next),
            Self::new(base | 7, next),
        ]
    }

    /// Compute the `Extent3d` world bounds of this cell inside a cubic root domain.
    ///
    /// Returns `None` if `self.level > 21` (exceeding 63-bit Morton coordinates), if any decoded
    /// coordinate is `>= 2^level`, or if `root_size` is not strictly positive and finite.
    #[must_use]
    pub fn bounds(&self, root_min: [f64; 3], root_size: f64) -> Option<Extent3d> {
        if self.level > 21 || !root_size.is_finite() || root_size <= 0.0 {
            return None;
        }
        let [ix, iy, iz] = self.coords();
        let grid = 1u32 << self.level;
        if ix >= grid || iy >= grid || iz >= grid {
            return None;
        }
        let denom = f64::from(grid);
        let step = root_size / denom;
        let lo = Point3::new(
            root_min[0] + f64::from(ix) * step,
            root_min[1] + f64::from(iy) * step,
            root_min[2] + f64::from(iz) * step,
        );
        let hi = Point3::new(lo.x + step, lo.y + step, lo.z + step);
        Extent3d::from_corners(lo, hi)
    }

    /// Pack into 16 little-endian bytes matching the `#[repr(C)]` GPU layout.
    #[must_use]
    pub fn to_le_bytes(&self) -> [u8; 16] {
        let mut out = [0u8; 16];
        write_u32(&mut out, 0, self.morton_lo);
        write_u32(&mut out, 4, self.morton_hi);
        write_u32(&mut out, 8, self.level);
        write_u32(&mut out, 12, self.flags);
        out
    }
}

/// Flat 32-byte, 16-byte-aligned candidate `(site_a, site_b, seed_box)` output record
/// produced by a [`crate::spatial::SpatialSiteOracle`].
#[derive(Debug, Clone, Copy, PartialEq)]
#[repr(C, align(16))]
pub struct CandidateSitePair {
    /// Lower canonical site index (`site_a <= site_b` after canonicalization).
    pub site_a: u32,
    /// Higher canonical site index.
    pub site_b: u32,
    /// Low 32 bits of the originating octree cell's Morton code.
    pub morton_lo: u32,
    /// High 32 bits of the originating octree cell's Morton code.
    pub morton_hi: u32,
    /// Center of the octree seed cell.
    pub box_center: [f32; 3],
    /// Half-extent of the cubic seed cell (positive).
    pub half_extent: f32,
}

impl CandidateSitePair {
    /// Full 64-bit Morton code of the seed cell.
    #[must_use]
    pub const fn morton(&self) -> u64 {
        (self.morton_lo as u64) | ((self.morton_hi as u64) << 32)
    }

    /// Canonical ordering key `(site_a, site_b, morton)` for the post-oracle sort barrier.
    #[must_use]
    pub const fn canonical_key(&self) -> (u32, u32, u64) {
        (self.site_a, self.site_b, self.morton())
    }

    /// Seed box as an `f64` `Extent3d` centered at `box_center` with radius `half_extent`.
    #[must_use]
    pub fn seed_extent(&self) -> Option<Extent3d> {
        let h = f64::from(self.half_extent.max(0.0));
        let cx = f64::from(self.box_center[0]);
        let cy = f64::from(self.box_center[1]);
        let cz = f64::from(self.box_center[2]);
        Extent3d::from_corners(
            Point3::new(cx - h, cy - h, cz - h),
            Point3::new(cx + h, cy + h, cz + h),
        )
    }

    /// Pack into 32 little-endian bytes matching the `#[repr(C)]` GPU layout.
    #[must_use]
    pub fn to_le_bytes(&self) -> [u8; 32] {
        let mut out = [0u8; 32];
        write_u32(&mut out, 0, self.site_id_a());
        write_u32(&mut out, 4, self.site_id_b());
        write_u32(&mut out, 8, self.morton_lo);
        write_u32(&mut out, 12, self.morton_hi);
        write_f32(&mut out, 16, self.box_center[0]);
        write_f32(&mut out, 20, self.box_center[1]);
        write_f32(&mut out, 24, self.box_center[2]);
        write_f32(&mut out, 28, self.half_extent);
        out
    }

    const fn site_id_a(&self) -> u32 {
        self.site_a
    }

    const fn site_id_b(&self) -> u32 {
        self.site_b
    }
}

/// Flat narrow-band scene snapshot ready for both CPU and future GPU broadphase oracles.
///
/// Built within `~2.5 * max(R_eff)` of flagged blend edges using contiguous `Vec` arrays
/// indexed by `u32` (no pointer trees, no `Arc<Surface>`, no trait objects).
#[derive(Debug, Clone, PartialEq)]
pub struct SpatialBandSnapshot {
    /// Minimum corner of the cubic root octree domain.
    pub root_min: [f64; 3],
    /// Side length of the cubic root octree domain (strictly positive, finite).
    pub root_size: f64,
    /// Maximum effective footprint radius across the active blend neighborhood.
    pub max_r_eff: f64,
    /// Flat BVH nodes indexing [`Self::tris`].
    pub nodes: Vec<FlatBvhNode>,
    /// Chord-bounded proxy triangles for `Surface::Nurbs` and `Surface::Procedural` sites.
    pub tris: Vec<FlatProxyTri>,
    /// Analytic surfaces and 1D hold-line edge primitives.
    pub primitives: Vec<FlatAnalyticSite>,
    /// Per-site metadata indexed by `site_id`.
    pub sites: Vec<SiteMeta>,
    /// Narrow-band axis-aligned boxes (`[min_x, min_y, min_z, max_x, max_y, max_z]`)
    /// around flagged blend edges that restrict octree refinement to the active band.
    pub active_band_boxes: Vec<[f32; 6]>,
}

impl SpatialBandSnapshot {
    /// Validate that root bounds and internal indices are finite and in range.
    #[must_use]
    pub fn is_well_formed(&self) -> bool {
        if !self.root_size.is_finite()
            || self.root_size <= 0.0
            || !self.max_r_eff.is_finite()
            || self.max_r_eff < 0.0
            || !self.root_min.iter().all(|v| v.is_finite())
        {
            return false;
        }
        let site_count = self.sites.len();
        for (i, s) in self.sites.iter().enumerate() {
            if usize::try_from(s.site_id).ok() != Some(i)
                || s.site_role().is_none()
                || !s.r_eff_min.is_finite()
                || !s.r_eff_max.is_finite()
                || !s.chord_margin.is_finite()
                || s.r_eff_min < 0.0
                || s.r_eff_max < s.r_eff_min
                || s.chord_margin < 0.0
            {
                return false;
            }
        }
        for p in &self.primitives {
            if usize::try_from(p.site_id)
                .ok()
                .is_none_or(|id| id >= site_count)
                || p.analytic_kind().is_none()
                || p.role().is_none()
                || !p.a.iter().all(|v| v.is_finite())
                || !p.b.iter().all(|v| v.is_finite())
                || !p.c.iter().all(|v| v.is_finite())
            {
                return false;
            }
        }
        for t in &self.tris {
            if usize::try_from(t.site_id)
                .ok()
                .is_none_or(|id| id >= site_count)
                || !t.v0.iter().all(|v| v.is_finite())
                || !t.v1.iter().all(|v| v.is_finite())
                || !t.v2.iter().all(|v| v.is_finite())
                || !t.chord_margin.is_finite()
                || t.chord_margin < 0.0
            {
                return false;
            }
        }
        let node_count = self.nodes.len();
        let tri_count = self.tris.len();
        if tri_count > 0 && node_count == 0 {
            return false;
        }
        for n in &self.nodes {
            if !n.min.iter().all(|v| v.is_finite())
                || !n.max.iter().all(|v| v.is_finite())
                || n.min[0] > n.max[0]
                || n.min[1] > n.max[1]
                || n.min[2] > n.max[2]
            {
                return false;
            }
            if let Some((first, count)) = n.leaf_range() {
                let Some(end) = usize::try_from(first)
                    .ok()
                    .and_then(|f| usize::try_from(count).ok().and_then(|c| f.checked_add(c)))
                else {
                    return false;
                };
                if end > tri_count {
                    return false;
                }
            } else if let Some((l, r)) = n.children()
                && (usize::try_from(l).ok().is_none_or(|i| i >= node_count)
                    || usize::try_from(r).ok().is_none_or(|i| i >= node_count))
            {
                return false;
            }
        }
        if node_count > 0 {
            // Iterative 3-color DFS across all BVH nodes to reject self-loops and cycles
            // (prevents non-termination in stack-based CPU or GPU BVH traversal).
            let mut color = vec![0_u8; node_count];
            let mut stack: Vec<(usize, bool)> = Vec::new();
            for start in 0..node_count {
                if color.get(start).copied().unwrap_or(2) != 0 {
                    continue;
                }
                stack.push((start, false));
                while let Some((idx, expanded)) = stack.pop() {
                    if expanded {
                        if let Some(c) = color.get_mut(idx) {
                            *c = 2;
                        }
                        continue;
                    }
                    let state = color.get(idx).copied().unwrap_or(2);
                    if state == 2 {
                        continue;
                    }
                    if state == 1 {
                        return false;
                    }
                    if let Some(c) = color.get_mut(idx) {
                        *c = 1;
                    }
                    stack.push((idx, true));
                    if let Some(node) = self.nodes.get(idx)
                        && let Some((l, r)) = node.children()
                    {
                        let (Ok(li), Ok(ri)) = (usize::try_from(l), usize::try_from(r)) else {
                            return false;
                        };
                        if li >= node_count || ri >= node_count {
                            return false;
                        }
                        if color.get(li).copied().unwrap_or(0) == 1
                            || color.get(ri).copied().unwrap_or(0) == 1
                        {
                            return false;
                        }
                        if color.get(ri).copied().unwrap_or(2) == 0 {
                            stack.push((ri, false));
                        }
                        if color.get(li).copied().unwrap_or(2) == 0 {
                            stack.push((li, false));
                        }
                    }
                }
            }
        }
        for b in &self.active_band_boxes {
            if !b.iter().all(|v| v.is_finite()) || b[0] > b[3] || b[1] > b[4] || b[2] > b[5] {
                return false;
            }
        }
        true
    }
}

/// Encode 21-bit 3D integer coordinates `(ix, iy, iz)` into a 63-bit Morton code.
#[must_use]
pub const fn morton_encode_3d(ix: u32, iy: u32, iz: u32) -> u64 {
    part1by2(ix) | (part1by2(iy) << 1) | (part1by2(iz) << 2)
}

/// Decode a 63-bit Morton code back into 21-bit 3D integer coordinates `[ix, iy, iz]`.
#[must_use]
pub const fn morton_decode_3d(code: u64) -> [u32; 3] {
    [
        compact1by2(code),
        compact1by2(code >> 1),
        compact1by2(code >> 2),
    ]
}

const fn part1by2(n: u32) -> u64 {
    let mut x = (n & 0x001F_FFFF) as u64;
    x = (x | (x << 32)) & 0x001F_0000_0000_FFFF;
    x = (x | (x << 16)) & 0x001F_0000_FF00_00FF;
    x = (x | (x << 8)) & 0x100F_00F0_0F00_F00F;
    x = (x | (x << 4)) & 0x10C3_0C30_C30C_30C3;
    x = (x | (x << 2)) & 0x1249_2492_4924_9249;
    x
}

const fn compact1by2(code: u64) -> u32 {
    let mut x = code & 0x1249_2492_4924_9249;
    x = (x | (x >> 2)) & 0x10C3_0C30_C30C_30C3;
    x = (x | (x >> 4)) & 0x100F_00F0_0F00_F00F;
    x = (x | (x >> 8)) & 0x001F_0000_FF00_00FF;
    x = (x | (x >> 16)) & 0x001F_0000_0000_FFFF;
    x = (x | (x >> 32)) & 0x001F_FFFF;
    x as u32
}

/// Convert `f64` to `f32` rounding toward `-infinity` so lower bounds stay conservative.
#[must_use]
pub fn f64_to_f32_down(v: f64) -> f32 {
    #[allow(clippy::cast_possible_truncation)]
    let f = v as f32;
    if f == f32::INFINITY && v.is_finite() {
        f32::MAX
    } else if f64::from(f) > v && f.is_finite() {
        f.next_down()
    } else {
        f
    }
}

/// Convert `f64` to `f32` rounding toward `+infinity` so upper bounds stay conservative.
#[must_use]
pub fn f64_to_f32_up(v: f64) -> f32 {
    #[allow(clippy::cast_possible_truncation)]
    let f = v as f32;
    if f == f32::NEG_INFINITY && v.is_finite() {
        f32::MIN
    } else if f64::from(f) < v && f.is_finite() {
        f.next_up()
    } else {
        f
    }
}

/// Conservative ULP slack for a coordinate/parameter stored in `f32`.
#[must_use]
pub fn f32_ulp_margin(scale: f64) -> f64 {
    // 2 * f32::EPSILON (~2.38e-7) relative + small floor covers rounding of 3D coords.
    let s = scale.abs().max(1.0);
    s * f64::from(f32::EPSILON) * 4.0 + 1.0e-7
}

fn write_u32(buf: &mut [u8], offset: usize, value: u32) {
    let bytes = value.to_le_bytes();
    if let Some(dst) = buf.get_mut(offset..offset + 4) {
        dst.copy_from_slice(&bytes);
    }
}

fn write_f32(buf: &mut [u8], offset: usize, value: f32) {
    write_u32(buf, offset, value.to_bits());
}

// Compile-time 16-byte alignment and size guarantees for GPU storage buffer compatibility.
const _: () = assert!(size_of::<FlatBvhNode>() == 32);
const _: () = assert!(align_of::<FlatBvhNode>() == 16);
const _: () = assert!(size_of::<FlatAnalyticSite>() == 64);
const _: () = assert!(align_of::<FlatAnalyticSite>() == 16);
const _: () = assert!(size_of::<FlatProxyTri>() == 48);
const _: () = assert!(align_of::<FlatProxyTri>() == 16);
const _: () = assert!(size_of::<SiteMeta>() == 32);
const _: () = assert!(align_of::<SiteMeta>() == 16);
const _: () = assert!(size_of::<OctreeCellKey>() == 16);
const _: () = assert!(align_of::<OctreeCellKey>() == 16);
const _: () = assert!(size_of::<CandidateSitePair>() == 32);
const _: () = assert!(align_of::<CandidateSitePair>() == 16);
