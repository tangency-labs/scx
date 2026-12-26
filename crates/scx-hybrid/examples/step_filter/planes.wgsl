// Written for solidcorex. Apache-2.0.
// Same node buffer as the threshold filter. A leaf holds its 1-based
// position in the snapshot's face iteration order.
struct Patch {
    outward: i32, // signed 1-based axis or zero to disable this face
    u: u32,
    start: vec2<i32>,
    step: vec2<i32>,
    inside: array<u32, 8>,
}

@group(0) @binding(3) var<storage, read> patches: array<Patch>;

fn projected(q: vec4<i32>) -> u32 {
    if (q.w < 0) { return 0u; }
    // The two smallest lower bounds on distance to individual faces.
    // Include ties, so coincident bounds can never win the strict test.
    var first = 0x7fffffffi;
    var second = first;
    var candidate = 0u;
    var i = 0u;
    while (i < arrayLength(&nodes)) {
        let node = nodes[i];
        let d = max(node.lo - (q.xyz + vec3<i32>(1)), q.xyz - node.hi);
        let gap = max(0, max(d.x, max(d.y, d.z)));
        if (gap >= second) {
            i = node.end;
            continue;
        }
        if (node.leaf != 0u) {
            if (gap < first) {
                second = first;
                first = gap;
                candidate = i;
            } else {
                second = gap;
            }
        }
        i++;
    }
    let node = nodes[candidate];
    let slot = node.leaf - 1u;
    let out_axis = patches[slot].outward;
    if (out_axis == 0) { return 0u; }
    let n = u32(abs(out_axis) - 1);
    // Require the query cell to lie strictly on one side. The face box
    // contains the support height, so this bounds the projected distance.
    if (q[n] <= node.hi[n] && q[n]+1 >= node.lo[n]) { return 0u; }
    let upper = max(node.hi[n] - q[n], q[n]+1 - node.lo[n]);
    if (upper >= second) { return 0u; }

    // Closed query cell [q, q+1] fits a single tile when its integer
    // lower corner is in that tile's half-open span.
    let u = patches[slot].u;
    let v = 3u - n - u;
    let delta = vec2<i32>(q[u], q[v]) - patches[slot].start;
    if (any(delta < vec2<i32>(0))) { return 0u; }
    let tile = vec2<u32>(delta / patches[slot].step);
    if (any(tile >= vec2<u32>(16u))) { return 0u; }
    let bit = 16u * tile.y + tile.x;
    let word = patches[slot].inside[bit / 32u];
    return select(0u, node.leaf, (word & (1u << (bit % 32u))) != 0u);
}

@compute @workgroup_size(64)
fn distance_slots(@builtin(global_invocation_id) id: vec3<u32>) {
    if (id.x < arrayLength(&queries)) {
        masks[id.x] = projected(queries[id.x]);
    }
}
