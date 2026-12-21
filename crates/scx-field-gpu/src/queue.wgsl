// Written for solidcorex.
// One queue entry is a contiguous range of points in logical input order.
// A single invocation reserves a chunk before any of its workgroups run.
struct Reservation {
    count: u32,
    available: u32,
    cutoff: u32,
    spent: u32,
    @align(128) stop: atomic<u32>,
}
@group(0) @binding(2) var<storage, read_write> job: Reservation;
@group(0) @binding(3) var<storage, read_write> args: array<u32, 3>;

@compute @workgroup_size(1)
fn reserve() {
    // Divide before multiplying, so spent <= available even at u32::MAX.
    // The queue host limits count to 65536 and binds exactly count points.
    let n = min(job.count, job.available / work_per_point);
    job.cutoff = n;
    job.spent = n * work_per_point;
    let groups = n / 64u + select(0u, 1u, n % 64u != 0u);
    args[0] = select(groups, 0u, atomicLoad(&job.stop) != 0u);
    args[1] = 1u;
    args[2] = 1u;
}

var<workgroup> halted: u32;
@compute @workgroup_size(64)
fn queued(@builtin(global_invocation_id) gid: vec3<u32>,
          @builtin(local_invocation_index) lane: u32) {
    if (lane == 0u) {
        halted = atomicLoad(&job.stop);
    }
    workgroupBarrier();
    if (halted != 0u || gid.x >= job.cutoff) { return; }
    evaluate_point(gid.x);
    // A failed job is discarded, so sibling groups can stop early.
    if (invalid_sample) { atomicStore(&job.stop, 2u); }
}
