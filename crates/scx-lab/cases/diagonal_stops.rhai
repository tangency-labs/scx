// Written for solidcorex. Apache-2.0.
// Two locating stops on one base. The second slides past the corner of
// the first. Its two gaps can close independently. A shared strip is a
// coplanar join, but contact only along a vertical line is non-manifold.
// Below the top of the base the two stops already lie inside the base.
describe("diagonal_stops", "Move two locating stops from separate pads through line contact to a shared wall or an overlap");

let dx = param("dx", 1.0, #{ min: -3.0, max: 3.0, unit: "mm" });
let dy = param("dy", 1.0, #{ min: -3.0, max: 3.0, unit: "mm" });
let at = |x, y, z| frame([x, y, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
let base = box(at.call(0.0, 0.0, 0.0), 36.0, 32.0, 4.0);
let fixed = box(at.call(6.0, 6.0, 3.0), 10.0, 8.0, 9.0);
let sliding = box(at.call(16.0 + dx, 14.0 + dy, 3.0), 10.0, 8.0, 9.0);
let out = union(union(base, fixed), sliding);
let overlap = if dx < 0.0 && dy < 0.0 { dx * dy } else { 0.0 };
// At (0,0) four side faces meet along (16,14,z), 4 < z < 12.
// Inspect incidence or a refusal there, not just the unchanged volume.
if dx != 0.0 || dy != 0.0 {
    expect(out, #{ check: "clean", solids: 1, volume: [5888.0 - 8.0 * overlap, 0.0001] });
}
show(out);

sweep("corner", #{ dx: [-2.0, -0.0001, 0.0, 0.0001, 2.0], dy: [-2.0, 0.0, 2.0] });
gate(#{});
gate(#{ dx: -2.0, dy: -1.0 });
gate(#{ dx: 0.0, dy: -2.0 });
