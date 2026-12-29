// Written for solidcorex. Apache-2.0.
// A sheet of a floor 40 x 30 with a rib stitched on it, thickened by `wall` to each side as one
// piece (PF7243, D194). The floor is in two halves that meet under the rib: `past` of it lies on
// one side of the rib's foot, 40 - past on the other.
// - The rib leans `lean` degrees from upright and is `high` along itself. Above the floor's top it
//   is 2 wall thick and high - wall / cos(lean) long, so that much is added to the floor.
// - high <= wall (upright), where neither end overhangs: the rib is wholly inside the floor and
//   adds nothing.
// - An upright rib nearer to an end of the floor than `wall` stands out over that end: by
//   wall - past, or by wall - (40 - past) at the other. Beside the floor, below its top, it is as
//   deep as the smaller of `high` and `wall`.
// The case gives no volume for a leaning rib so low that a corner of its end is in the floor, or so
// near an end of the floor that it reaches over it.

describe("thicken_floor_with_rib", "A floor with a rib on it, stitched as one sheet and thickened to both sides");

let lean = param("lean", 0.0, #{ min: 0.0, max: 75.0, unit: "deg" });
let high = param("high", 20.0, #{ min: 0.2, max: 40.0, unit: "mm" });
let past = param("past", 20.0, #{ min: 0.1, max: 39.0, unit: "mm" });
let wall = param("wall", 1.0, #{ min: 0.1, max: 4.0, unit: "mm" });

// a half of the floor, `l` along x from `x`
let flat = |x, l| sheet(frame([x, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]), line(l), 30.0);
let up = [sin_deg(lean), 0.0, cos_deg(lean)];
let rib = sheet(frame([0.0, 0.0, 0.0], up, [cos_deg(lean), 0.0, -sin_deg(lean)]), line(high), 30.0);

let out = thicken(stitch([flat.call(past - 40.0, 40.0 - past), flat.call(0.0, past), rib]), wall, wall);

let floor = 2400.0 * wall;
let least = |a, b| if a < b { a } else { b };
let over = |a| if a > 0.0 { a } else { 0.0 };
if lean == 0.0 {
    let above = over.call(high - wall);
    // past an end of the floor the rib goes down to the floor's middle only
    let beside = (over.call(wall - past) + over.call(wall - (40.0 - past))) * least.call(high, wall);
    expect(out, #{ check: "clean", solids: 1, volume: [floor + 30.0 * (2.0 * wall * above + beside), 1e-6] });
} else if high * cos_deg(lean) - wall * sin_deg(lean) >= wall && past >= (high + wall) * sin_deg(lean) + wall * cos_deg(lean) && 40.0 - past >= wall * cos_deg(lean) {
    expect(out, #{ check: "clean", solids: 1, volume: [floor + 60.0 * wall * (high - wall / cos_deg(lean)), 1e-6] });
} else {
    expect(out, #{ check: "clean", solids: 1 });
}
show(out);

sweep("rib", #{ high: [0.5, 1.0, 1.5, 20.0], past: [0.5, 1.0, 20.0] });
sweep("lean", #{ lean: [0.0, 20.0, 60.0], high: [2.0, 10.0, 20.0] });
sweep("both_ends", #{ past: [1.0, 2.0, 38.0, 39.0], high: [1.0, 3.0, 20.0], wall: [2.0, 4.0] });
sweep("lean_far_end", #{ lean: [20.0, 60.0], past: [37.0, 39.0], wall: [2.0] });

gate(#{});
