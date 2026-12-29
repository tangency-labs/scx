// Written for solidcorex. Apache-2.0.
// A sheet of a floor 40 x 30 with two upright ribs that cross on it, one along each side of the
// floor, thickened by `wall` to each side as one piece (PF7243, D194). The ribs share an edge of
// four faces above the floor, and the floor's four quarters and the ribs meet in one point.
// - Above the floor's top the ribs are 2 wall thick, 40 and 30 long, and share a square of
//   2 wall x 2 wall: (140 wall - 4 wall^2) (high - wall) is added to the floor.
// - high <= wall: both ribs are wholly inside the floor and add nothing.
// - `along` and `across` place the crossing, measured from the floor's corner. It stays 4 or more
//   from every side, and `wall` is 4 at most, so no rib stands out over the floor's end.

describe("thicken_crossed_ribs", "A floor with two ribs that cross on it, stitched as one sheet and thickened to both sides");

let high = param("high", 20.0, #{ min: 0.2, max: 40.0, unit: "mm" });
let along = param("along", 20.0, #{ min: 4.0, max: 36.0, unit: "mm" });
let across = param("across", 15.0, #{ min: 4.0, max: 26.0, unit: "mm" });
let wall = param("wall", 1.0, #{ min: 0.1, max: 4.0, unit: "mm" });

// a quarter of the floor from (x, y); a half of the rib along x, and of the one along y
let flat = |x, y, l, w| sheet(frame([x, y, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]), line(l), w);
let by_x = |x, l| sheet(frame([x, across, 0.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]), line(high), l);
let by_y = |y, l| sheet(frame([along, y, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), line(high), l);

let out = thicken(stitch([
    flat.call(0.0, 0.0, along, across),
    flat.call(along, 0.0, 40.0 - along, across),
    flat.call(0.0, across, along, 30.0 - across),
    flat.call(along, across, 40.0 - along, 30.0 - across),
    by_x.call(0.0, along),
    by_x.call(along, 40.0 - along),
    by_y.call(0.0, across),
    by_y.call(across, 30.0 - across),
]), wall, wall);

let above = if high > wall { high - wall } else { 0.0 };
let volume = 2400.0 * wall + (140.0 * wall - 4.0 * wall * wall) * above;
expect(out, #{ check: "clean", solids: 1, volume: [volume, 1e-6] });
show(out);

sweep("crossing", #{ along: [4.0, 12.0, 20.0], across: [4.0, 15.0] });
sweep("high", #{ high: [0.5, 1.0, 1.5, 20.0], wall: [0.5, 1.0, 2.0] });
sweep("corners", #{ along: [4.0, 36.0], across: [4.0, 26.0], wall: [4.0], high: [3.0, 20.0] });

gate(#{});
