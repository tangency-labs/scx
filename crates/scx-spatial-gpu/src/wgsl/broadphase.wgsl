// Written for solidcorex. Apache-2.0.
// Tier-3 narrow-band spatial broadphase compute shader (`std430` storage layouts match
// `scx_algo::spatial::types` `#[repr(C, align(16))]` structs byte-for-byte).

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
};

struct FlatBvhNode {
    min_x: f32,
    min_y: f32,
    min_z: f32,
    left_or_first: u32,
    max_x: f32,
    max_y: f32,
    max_z: f32,
    count_or_right: u32,
};

struct FlatAnalyticSite {
    a: vec4<f32>,
    b: vec4<f32>,
    c: vec4<f32>,
    site_id: u32,
    entity_raw: u32,
    kind: u32,
    role_and_flags: u32,
};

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
};

struct SiteMeta {
    site_id: u32,
    entity_raw: u32,
    role: u32,
    flags: u32,
    r_eff_min: f32,
    r_eff_max: f32,
    chord_margin: f32,
    group_id: u32,
};

struct OctreeCellKey {
    morton_lo: u32,
    morton_hi: u32,
    level: u32,
    flags: u32,
};

struct CandidateSitePair {
    site_a: u32,
    site_b: u32,
    morton_lo: u32,
    morton_hi: u32,
    box_center_x: f32,
    box_center_y: f32,
    box_center_z: f32,
    half_extent: f32,
};

struct CandidateCounter {
    count: atomic<u32>,
};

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

fn compact1by2(x_in: u32) -> u32 {
    var x = x_in & 0x09249249u;
    x = (x ^ (x >> 2u)) & 0x030c30c3u;
    x = (x ^ (x >> 4u)) & 0x0300f00fu;
    x = (x ^ (x >> 8u)) & 0xff0000ffu;
    x = (x ^ (x >> 16u)) & 0x000003ffu;
    return x;
}

fn cell_bounds(cell: OctreeCellKey) -> array<vec3<f32>, 2> {
    let ix = compact1by2(cell.morton_lo);
    let iy = compact1by2(cell.morton_lo >> 1u);
    let iz = compact1by2(cell.morton_lo >> 2u);
    let shift = min(cell.level, 10u);
    let step = params.root_size / f32(1u << shift);
    let lo = vec3<f32>(
        params.root_min_x + f32(ix) * step,
        params.root_min_y + f32(iy) * step,
        params.root_min_z + f32(iz) * step,
    );
    return array<vec3<f32>, 2>(lo, lo + vec3<f32>(step, step, step));
}

fn box_to_box_min_dist(a_lo: vec3<f32>, a_hi: vec3<f32>, b_lo: vec3<f32>, b_hi: vec3<f32>) -> f32 {
    let d = max(max(b_lo - a_hi, a_lo - b_hi), vec3<f32>(0.0));
    return length(d);
}

fn analytic_lower_bound(center: vec3<f32>, radius_bound: f32, site: FlatAnalyticSite) -> f32 {
    let kind = site.kind;
    if (kind == 0u) {
        // Plane
        let d = abs(dot(center - site.a.xyz, site.b.xyz));
        return max(0.0, d - radius_bound - site.c.x);
    } else if (kind == 1u) {
        // Cylinder
        let v = center - site.a.xyz;
        let perp = v - site.b.xyz * dot(v, site.b.xyz);
        let d = abs(length(perp) - site.a.w);
        return max(0.0, d - radius_bound - site.c.x);
    } else if (kind == 3u) {
        // Sphere
        let d = abs(length(center - site.a.xyz) - site.a.w);
        return max(0.0, d - radius_bound - site.c.x);
    } else if (kind == 4u) {
        // Torus
        let v = center - site.a.xyz;
        let axial = dot(v, site.b.xyz);
        let radial = length(v - site.b.xyz * axial);
        let q = vec2<f32>(radial - site.a.w, axial);
        let d = abs(length(q) - site.b.w);
        return max(0.0, d - radius_bound - site.c.x);
    } else if (kind == 5u) {
        // Line segment
        let ab = site.b.xyz - site.a.xyz;
        let denom = max(dot(ab, ab), 1e-12);
        let t = clamp(dot(center - site.a.xyz, ab) / denom, 0.0, 1.0);
        let d = length(center - (site.a.xyz + ab * t));
        return max(0.0, d - radius_bound - site.c.x);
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
    let half_ext = 0.5 * (hi.x - lo.x);
    let diag_rad = half_ext * 1.7320508;

    // Conservative site activation within the cell's inflated ball radius (max_r_eff).
    var active_ids: array<u32, 32>;
    var active_len: u32 = 0u;

    for (var i: u32 = 0u; i < params.analytic_count; i = i + 1u) {
        let s = analytic_sites[i];
        let meta = site_meta[s.site_id];
        let reach = max(meta.r_eff_max, params.max_r_eff) + meta.chord_margin + params.band_margin;
        let lb = analytic_lower_bound(center, diag_rad, s);
        if (lb <= reach && active_len < 32u) {
            active_ids[active_len] = s.site_id;
            active_len = active_len + 1u;
        }
    }

    // Iterative stack-based flat-BVH traversal for NURBS / Procedural proxy triangles.
    if (params.node_count > 0u) {
        var stack: array<u32, 32>;
        var sp: u32 = 0u;
        stack[0] = 0u;
        sp = 1u;
        let bvh_reach = params.max_r_eff + params.band_margin;
        while (sp > 0u) {
            sp = sp - 1u;
            let ni = stack[sp];
            let node = bvh_nodes[ni];
            let dist = box_to_box_min_dist(
                lo,
                hi,
                vec3<f32>(node.min_x, node.min_y, node.min_z),
                vec3<f32>(node.max_x, node.max_y, node.max_z),
            );
            if (dist > bvh_reach) {
                continue;
            }
            if ((node.count_or_right & BVH_LEAF_MASK) != 0u) {
                let first = node.left_or_first;
                let cnt = node.count_or_right & (~BVH_LEAF_MASK);
                for (var t: u32 = 0u; t < cnt; t = t + 1u) {
                    let tri = proxy_tris[first + t];
                    if (active_len < 32u) {
                        var seen = false;
                        for (var k: u32 = 0u; k < active_len; k = k + 1u) {
                            if (active_ids[k] == tri.site_id) {
                                seen = true;
                                break;
                            }
                        }
                        if (!seen) {
                            active_ids[active_len] = tri.site_id;
                            active_len = active_len + 1u;
                        }
                    }
                }
            } else if (sp + 2u <= 32u) {
                stack[sp] = node.left_or_first;
                stack[sp + 1u] = node.count_or_right;
                sp = sp + 2u;
            }
        }
    }

    // Emit unordered candidate pairs across distinct site groups; host applies canonicalize_candidates.
    for (var i: u32 = 0u; i < active_len; i = i + 1u) {
        let sa = active_ids[i];
        let ma = site_meta[sa];
        for (var j: u32 = i + 1u; j < active_len; j = j + 1u) {
            let sb = active_ids[j];
            let mb = site_meta[sb];
            let a_active = (ma.role == ROLE_PRIMARY_SUPPORT || ma.role == ROLE_SMOOTH_CONT);
            let b_active = (mb.role == ROLE_PRIMARY_SUPPORT || mb.role == ROLE_SMOOTH_CONT);
            if (!a_active && !b_active) {
                continue;
            }
            if (ma.group_id == mb.group_id && ma.role != ROLE_HOLD_LINE_EDGE && mb.role != ROLE_HOLD_LINE_EDGE) {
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
            }
        }
    }
}
