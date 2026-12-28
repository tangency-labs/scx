// Written for solidcorex. Apache-2.0.
// Appended to a trusted SCX preview shader. Entries 0..3 stay with that shader.
struct Grid {
    width: u32,
    height: u32,
    layers: u32,
    halo: u32,
    origin: vec3<f32>,
    pitch: f32,
    step_down: f32,
    band: f32,
    radius: u32,
    start: u32,
}

struct DepthMap {
    failed: atomic<u32>,
    depths: array<u32>,
}

struct Hits { near: atomic<u32>, inside: atomic<u32> }

@group(0) @binding(4) var<uniform> grid: Grid;
@group(0) @binding(5) var<storage, read_write> columns: array<Hits>;
@group(0) @binding(6) var<storage, read_write> result: DepthMap;

// Include the halo so the disk is never clipped at a display edge.
@compute @workgroup_size(64)
fn sample_columns(@builtin(global_invocation_id) id: vec3<u32>) {
    let stride = grid.width + 2u * grid.halo;
    let plane = stride * (grid.height + 2u * grid.halo);
    let i = grid.start + id.x;
    if (i >= plane * grid.layers) { return; }
    let index = i % plane;
    let layer = i / plane;
    let site = vec2<u32>(index % stride, index / stride);
    let xy = grid.origin.xy + (vec2<f32>(site) - f32(grid.halo)) * grid.pitch;
    let value = field(vec3<f32>(xy, grid.origin.z - f32(layer) * grid.step_down));
    if (invalid_sample || (bitcast<u32>(value) & 0x7f800000u) == 0x7f800000u) {
        atomicStore(&result.failed, 1u);
        return;
    }
    // Zero-filled counters encode a miss. Earlier samples win regardless of
    // scheduling, and even samples after a hit can invalidate the result.
    let rank = grid.layers - layer;
    if (value <= grid.band) { atomicMax(&columns[index].near, rank); }
    if (value < -grid.band) { atomicMax(&columns[index].inside, rank); }
}

// A vertical, flat-ended cutter samples all columns in an integer disk.
// Min over the disk commutes with taking the first hit along descending Z.
@compute @workgroup_size(64)
fn footprint(@builtin(global_invocation_id) id: vec3<u32>) {
    let centre = grid.start + id.x;
    if (centre >= grid.width * grid.height) { return; }
    let site = vec2<u32>(centre % grid.width, centre / grid.width);
    let stride = grid.width + 2u * grid.halo;
    var first = vec2<u32>(grid.layers);
    let r = i32(grid.radius);
    for (var y = -r; y <= r; y++) {
        for (var x = -r; x <= r; x++) {
            if (x*x + y*y <= r*r) {
                let p = site + vec2<u32>(vec2<i32>(x, y) + i32(grid.halo));
                let i = p.y * stride + p.x;
                let ranks = vec2<u32>(atomicLoad(&columns[i].near), atomicLoad(&columns[i].inside));
                first = min(first, vec2<u32>(grid.layers) - ranks);
            }
        }
    }
    result.depths[centre] = first.x | (first.y << 16u);
}
