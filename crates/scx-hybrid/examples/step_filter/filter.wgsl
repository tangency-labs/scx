// Written for solidcorex. Apache-2.0.
// Stackless preorder. A subtree occupies [i, nodes[i].end).
struct Node {
    lo: vec3<i32>,
    end: u32,
    hi: vec3<i32>,
    leaf: u32,
}

@group(0) @binding(0) var<storage, read> nodes: array<Node>;
@group(0) @binding(1) var<storage, read> queries: array<vec4<i32>>;
@group(0) @binding(2) var<storage, read_write> masks: array<u32>;

// A ray can meet the box only if both transverse intervals overlap
// and the far end of the box reaches the ray origin in that direction.
// Bits 0..5 stand for +X, -X, +Y, -Y, +Z, -Z.
fn blocked(lo: vec3<i32>, hi: vec3<i32>) -> u32 {
    let overlap = max(lo, hi) <= vec3<i32>(0);
    var bits = 0u;
    if (overlap.y && overlap.z) {
        if (hi.x <= 0) { bits |= 1u; }
        if (lo.x <= 0) { bits |= 2u; }
    }
    if (overlap.z && overlap.x) {
        if (hi.y <= 0) { bits |= 4u; }
        if (lo.y <= 0) { bits |= 8u; }
    }
    if (overlap.x && overlap.y) {
        if (hi.z <= 0) { bits |= 16u; }
        if (lo.z <= 0) { bits |= 32u; }
    }
    return bits;
}

fn outside_radius(gap: vec3<i32>, radius: i32) -> bool {
    if (any(gap > vec3<i32>(radius))) { return true; }
    // All three gaps are in [0, 32767]. Their squares sum to less than 2^32.
    let d = vec3<u32>(gap);
    return d.x*d.x + d.y*d.y + d.z*d.z > u32(radius * radius);
}

fn screen(q: vec4<i32>) -> u32 {
    if (q.w < 0 || q.w > 32767) { return 0u; }
    var free = 63u;
    var i = 0u;
    while (i < arrayLength(&nodes)) {
        let node = nodes[i];
        // The original point is in [q, q+1] on all three axes.
        // Inputs bounded by 2^28 keep all signed differences in range.
        let lo = node.lo - (q.xyz + vec3<i32>(1));
        let hi = q.xyz - node.hi;
        let far = outside_radius(max(max(lo, hi), vec3<i32>(0)), q.w);
        let rays = blocked(lo, hi) & free;
        if (node.leaf != 0u) {
            if (!far) { return 0u; }
            free &= ~rays;
            if (free == 0u) { return 0u; }
        } else if (far && rays == 0u) {
            // Every enclosed leaf misses both the ball and all remaining rays.
            i = node.end;
            continue;
        }
        i++;
    }
    return free;
}

@compute @workgroup_size(64)
fn main(@builtin(global_invocation_id) id: vec3<u32>) {
    if (id.x < arrayLength(&queries)) {
        masks[id.x] = screen(queries[id.x]);
    }
}
