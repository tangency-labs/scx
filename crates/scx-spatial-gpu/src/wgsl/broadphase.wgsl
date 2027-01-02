// Written for solidcorex. Apache-2.0.
// Tier-3 narrow-band spatial broadphase compute shader (`std430` storage layouts match
// `scx_algo::spatial::types` `#[repr(C, align(16))]` structs byte-for-byte).
// Keep traversal logic, margins, and filters in sync with the pure-Rust `f32` mirror in
// `crates/scx-spatial-gpu/src/lib.rs` (`run_wgsl_f32_mirror` /
// `wgsl_f32_mirror_is_conservative_superset_of_cpu_oracle`).

struct GpuQueryUniforms {
    root_min_x: f32,
    root_min_y: f32,
    root_min_z: f32,
    root_size: f32,
    max_r_eff: f32,
    band_margin: f32,
    site_count: u32,
    cell_count: u32,
    node_count: u32,
    analytic_count: u32,
    max_candidates: u32,
    _pad0: u32,
}

struct FlatBvhNode {
    min_x: f32,
    min_y: f32,
    min_z: f32,
    left_or_first: u32,
    max_x: f32,
    max_y: f32,
    max_z: f32,
    count_or_right: u32,
}

struct FlatAnalyticSite {
    a: vec4<f32>,
    b: vec4<f32>,
    c: vec4<f32>,
    site_id: u32,
    entity_raw: u32,
    kind: u32,
    role_and_flags: u32,
}

struct FlatProxyTri {
    v0_x: f32,
    v0_y: f32,
    v0_z: f32,
    site_id: u32,
    v1_x: f32,
    v1_y: f32,
    v1_z: f32,
    entity_raw: u32,
    v2_x: f32,
    v2_y: f32,
    v2_z: f32,
    chord_margin: f32,
}

struct SiteMeta {
    site_id: u32,
    entity_raw: u32,
    role: u32,
    flags: u32,
    r_eff_min: f32,
    r_eff_max: f32,
    chord_margin: f32,
    group_id: u32,
}

struct OctreeCellKey {
    morton_lo: u32,
    morton_hi: u32,
    level: u32,
    flags: u32,
}

struct CandidateSitePair {
    site_a: u32,
    site_b: u32,
    morton_lo: u32,
    morton_hi: u32,
    box_center_x: f32,
    box_center_y: f32,
    box_center_z: f32,
    half_extent: f32,
}

// 16-byte aligned atomic counter + explicit overflow flags (never silently drops sites,
// BVH stack entries, or emitted candidates).
struct CandidateCounter {
    count: atomic<u32>,
    site_overflow: atomic<u32>,
    candidate_overflow: atomic<u32>,
    stack_overflow: atomic<u32>,
}

@group(0) @binding(0) var<uniform> params: GpuQueryUniforms;
@group(0) @binding(1) var<storage, read> bvh_nodes: array<FlatBvhNode>;
@group(0) @binding(2) var<storage, read> analytic_sites: array<FlatAnalyticSite>;
@group(0) @binding(3) var<storage, read> proxy_tris: array<FlatProxyTri>;
@group(0) @binding(4) var<storage, read> site_meta: array<SiteMeta>;
@group(0) @binding(5) var<storage, read> active_cells: array<OctreeCellKey>;
@group(0) @binding(6) var<storage, read_write> out_counter: CandidateCounter;
@group(0) @binding(7) var<storage, read_write> out_candidates: array<CandidateSitePair>;

const BVH_LEAF_MASK: u32 = 0x80000000u;
const ROLE_PRIMARY_SUPPORT: u32 = 0u;
const ROLE_SMOOTH_CONT: u32 = 1u;
const ROLE_HOLD_LINE_EDGE: u32 = 2u;
const ROLE_EXEMPT_END_FACE: u32 = 3u;
const ROLE_FOREIGN_OBSTACLE: u32 = 4u;
const KIND_PLANE: u32 = 0u;
const KIND_CYLINDER: u32 = 1u;
const KIND_CONE: u32 = 2u;
const KIND_SPHERE: u32 = 3u;
const KIND_TORUS: u32 = 4u;
const KIND_LINE_SEG: u32 = 5u;
const KIND_ARC_SEG: u32 = 6u;
const GROUP_NONE: u32 = 0xffffffffu;
const MAX_ACTIVE_SITES: u32 = 32u;
const MAX_BVH_STACK: u32 = 64u;

// Conservative f32 ULP inflation matching CPU `f32_ulp_margin(scale)`:
// `16 * f32::EPSILON * max(abs(scale), 1.0) + 1e-6`.
fn f32_ulp_margin(scale: f32) -> f32 {
    return max(abs(scale), 1.0) * 1.9073486e-6 + 1.0e-6;
}

// Extract `count` bits spaced every 3 bits starting at bit 0 of `x_in`.
fn compact1by2_n(x_in: u32, count: u32) -> u32 {
    var out: u32 = 0u;
    for (var b: u32 = 0u; b < count; b = b + 1u) {
        let bit = (x_in >> (b * 3u)) & 1u;
        out = out | (bit << b);
    }
    return out;
}

// Full 64-bit Morton 3D decode across both `morton_lo` (bits 0..31) and `morton_hi` (bits 32..62),
// supporting all octree levels `0..=16` (up to 21 bits per axis) identically to CPU `morton_decode_3d`.
fn morton_decode_3d(lo: u32, hi: u32) -> vec3<u32> {
    let ix = compact1by2_n(lo, 11u) | (compact1by2_n(hi >> 1u, 10u) << 11u);
    let iy = compact1by2_n(lo >> 1u, 11u) | (compact1by2_n(hi >> 2u, 10u) << 11u);
    let iz = compact1by2_n(lo >> 2u, 10u) | (compact1by2_n(hi, 11u) << 10u);
    return vec3<u32>(ix, iy, iz);
}

fn cell_bounds(cell: OctreeCellKey) -> array<vec3<f32>, 2> {
    let coords = morton_decode_3d(cell.morton_lo, cell.morton_hi);
    let shift = min(cell.level, 16u);
    let cell_step = params.root_size / f32(1u << shift);
    let lo_raw = vec3<f32>(
        params.root_min_x + f32(coords.x) * cell_step,
        params.root_min_y + f32(coords.y) * cell_step,
        params.root_min_z + f32(coords.z) * cell_step,
    );
    let hi_raw = lo_raw + vec3<f32>(cell_step, cell_step, cell_step);
    let root_scale = max(
        max(abs(params.root_min_x), max(abs(params.root_min_y), abs(params.root_min_z))),
        abs(params.root_size),
    );
    let box_scale = max(
        max(abs(lo_raw.x), max(abs(lo_raw.y), abs(lo_raw.z))),
        max(abs(hi_raw.x), max(abs(hi_raw.y), abs(hi_raw.z))),
    );
    let scale = max(root_scale, box_scale);
    let eps = f32_ulp_margin(scale);
    return array<vec3<f32>, 2>(lo_raw - vec3<f32>(eps), hi_raw + vec3<f32>(eps));
}

fn box_to_box_min_dist(a_lo: vec3<f32>, a_hi: vec3<f32>, b_lo: vec3<f32>, b_hi: vec3<f32>) -> f32 {
    let d = max(max(b_lo - a_hi, a_lo - b_hi), vec3<f32>(0.0));
    return length(d);
}

fn analytic_lower_bound(center: vec3<f32>, radius_bound: f32, site: FlatAnalyticSite) -> f32 {
    let scale = max(
        max(abs(center.x), max(abs(center.y), abs(center.z))),
        max(
            max(abs(site.a.x), max(abs(site.a.y), abs(site.a.z))),
            max(abs(site.b.x), max(abs(site.b.y), abs(site.b.z))),
        ),
    );
    let eps = f32_ulp_margin(scale) + max(site.c.x, 0.0);
    let kind = site.kind;
    if (kind == KIND_PLANE) {
        let d = abs(dot(center - site.a.xyz, site.b.xyz));
        return max(0.0, d - radius_bound - eps);
    } else if (kind == KIND_CYLINDER) {
        let v = center - site.a.xyz;
        let perp = v - site.b.xyz * dot(v, site.b.xyz);
        let d = abs(length(perp) - site.a.w);
        return max(0.0, d - radius_bound - eps);
    } else if (kind == KIND_SPHERE) {
        let d = abs(length(center - site.a.xyz) - site.a.w);
        return max(0.0, d - radius_bound - eps);
    } else if (kind == KIND_TORUS) {
        let v = center - site.a.xyz;
        let axial = dot(v, site.b.xyz);
        let radial = length(v - site.b.xyz * axial);
        let q = vec2<f32>(radial - site.a.w, axial);
        let d = abs(length(q) - site.b.w);
        return max(0.0, d - radius_bound - eps);
    } else if (kind == KIND_LINE_SEG) {
        let ab = site.b.xyz - site.a.xyz;
        let denom = max(dot(ab, ab), 1.0e-12);
        let t = clamp(dot(center - site.a.xyz, ab) / denom, 0.0, 1.0);
        let d = length(center - (site.a.xyz + ab * t));
        return max(0.0, d - radius_bound - eps);
    } else if (kind == KIND_CONE || kind == KIND_ARC_SEG) {
        // Conservative zero lower bound for analytic kinds handled by exact refinement on CPU.
        return 0.0;
    }
    return 0.0;
}

@compute @workgroup_size(64)
fn broadphase_wavefront(@builtin(global_invocation_id) gid: vec3<u32>) {
    let idx = gid.x;
    if (idx >= params.cell_count) {
        return;
    }
    let cell = active_cells[idx];
    let bounds = cell_bounds(cell);
    let lo = bounds[0];
    let hi = bounds[1];
    let center = 0.5 * (lo + hi);
    let half_ext = 0.5 * max(hi.x - lo.x, max(hi.y - lo.y, hi.z - lo.z));
    let diag_rad = half_ext * 1.732051;
    let root_scale = max(
        max(abs(params.root_min_x), max(abs(params.root_min_y), abs(params.root_min_z))),
        abs(params.root_size),
    );
    let cell_scale = max(
        max(abs(center.x), max(abs(center.y), abs(center.z))),
        root_scale,
    );
    let cell_ulp = f32_ulp_margin(cell_scale);

    // Conservative site activation within the cell's inflated ball radius (max_r_eff).
    // Any cell exceeding MAX_ACTIVE_SITES records `out_counter.site_overflow = 1u` so the host
    // never silently loses candidates.
    var active_ids: array<u32, 32>;
    var active_len: u32 = 0u;

    for (var i: u32 = 0u; i < params.analytic_count; i = i + 1u) {
        let s = analytic_sites[i];
        let smeta = site_meta[s.site_id];
        if (smeta.role == ROLE_EXEMPT_END_FACE) {
            continue;
        }
        let reach = max(smeta.r_eff_max, params.max_r_eff) + max(smeta.chord_margin, 0.0) + params.band_margin + cell_ulp;
        let lb = analytic_lower_bound(center, diag_rad, s);
        if (lb <= reach) {
            var seen = false;
            for (var k: u32 = 0u; k < active_len; k = k + 1u) {
                if (active_ids[k] == s.site_id) {
                    seen = true;
                    break;
                }
            }
            if (!seen) {
                if (active_len < MAX_ACTIVE_SITES) {
                    active_ids[active_len] = s.site_id;
                    active_len = active_len + 1u;
                } else {
                    atomicStore(&out_counter.site_overflow, 1u);
                }
            }
        }
    }

    // Iterative stack-based flat-BVH traversal for NURBS / Procedural proxy triangles.
    if (params.node_count > 0u) {
        var stack: array<u32, 64>;
        var sp: u32 = 0u;
        stack[0] = 0u;
        sp = 1u;
        let bvh_reach = params.max_r_eff + params.band_margin + diag_rad + cell_ulp + 1.0e-3;
        while (sp > 0u) {
            sp = sp - 1u;
            let ni = stack[sp];
            let node = bvh_nodes[ni];
            let nmin = vec3<f32>(node.min_x, node.min_y, node.min_z);
            let nmax = vec3<f32>(node.max_x, node.max_y, node.max_z);
            let nscale = max(
                max(abs(nmin.x), max(abs(nmin.y), abs(nmin.z))),
                max(abs(nmax.x), max(abs(nmax.y), abs(nmax.z))),
            );
            let dist = box_to_box_min_dist(lo, hi, nmin, nmax);
            if (dist > bvh_reach + f32_ulp_margin(nscale)) {
                continue;
            }
            if ((node.count_or_right & BVH_LEAF_MASK) != 0u) {
                let first = node.left_or_first;
                let cnt = node.count_or_right & (~BVH_LEAF_MASK);
                for (var t: u32 = 0u; t < cnt; t = t + 1u) {
                    let tri = proxy_tris[first + t];
                    let tmeta = site_meta[tri.site_id];
                    if (tmeta.role == ROLE_EXEMPT_END_FACE) {
                        continue;
                    }
                    var seen = false;
                    for (var k: u32 = 0u; k < active_len; k = k + 1u) {
                        if (active_ids[k] == tri.site_id) {
                            seen = true;
                            break;
                        }
                    }
                    if (!seen) {
                        if (active_len < MAX_ACTIVE_SITES) {
                            active_ids[active_len] = tri.site_id;
                            active_len = active_len + 1u;
                        } else {
                            atomicStore(&out_counter.site_overflow, 1u);
                        }
                    }
                }
            } else if (sp + 2u <= MAX_BVH_STACK) {
                stack[sp] = node.left_or_first;
                stack[sp + 1u] = node.count_or_right;
                sp = sp + 2u;
            } else {
                atomicStore(&out_counter.stack_overflow, 1u);
            }
        }
    }

    // Emit unordered candidate pairs matching CPU `sites_may_interact`; host applies canonicalize_candidates.
    for (var i: u32 = 0u; i < active_len; i = i + 1u) {
        let sa = active_ids[i];
        let ma = site_meta[sa];
        if (ma.role == ROLE_EXEMPT_END_FACE) {
            continue;
        }
        for (var j: u32 = i + 1u; j < active_len; j = j + 1u) {
            let sb = active_ids[j];
            let mb = site_meta[sb];
            if (mb.role == ROLE_EXEMPT_END_FACE) {
                continue;
            }
            let a_support = (ma.role == ROLE_PRIMARY_SUPPORT || ma.role == ROLE_SMOOTH_CONT);
            let b_support = (mb.role == ROLE_PRIMARY_SUPPORT || mb.role == ROLE_SMOOTH_CONT);
            if (!a_support && !b_support) {
                continue;
            }
            if (a_support && b_support && ma.group_id != GROUP_NONE && ma.group_id == mb.group_id) {
                continue;
            }
            let slot = atomicAdd(&out_counter.count, 1u);
            if (slot < params.max_candidates) {
                out_candidates[slot] = CandidateSitePair(
                    min(sa, sb),
                    max(sa, sb),
                    cell.morton_lo,
                    cell.morton_hi,
                    center.x,
                    center.y,
                    center.z,
                    half_ext,
                );
            } else {
                atomicStore(&out_counter.candidate_overflow, 1u);
            }
        }
    }
}
