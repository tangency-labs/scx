// Written for solidcorex. Apache-2.0.
// An open enclosure cut by a rectangular cable port from y = -1 to 6.
// Its sill crosses the inside floor and its head breaks out through the rim.
// The tool is always between the side walls. Below the floor it removes a
// full 6 mm of depth, above it only the front wall. Integrate in two strips.
describe("vented_housing", "Cut a cable port through a hollow housing at the floor, within the wall or through the lip");

let wall = param("wall", 2.0, #{ min: 1.0, max: 4.0, unit: "mm" });
let sill = param("sill", 5.0, #{ min: 0.5, max: 14.0, unit: "mm" });
let treatment = choice("finish", "plain", ["plain", "round", "chamfer"]);
let size = param("size", 0.5, #{ min: 0.1, max: 3.0, unit: "mm" });
let up = [0.0, 0.0, 1.0];
let right = [1.0, 0.0, 0.0];
let block = box(frame([0.0, 0.0, 0.0], up, right), 40.0, 24.0, 16.0);
let tray = shell(block, [[20.0, 12.0, 16.0]], wall);
let v = 15360.0 - (40.0 - 2.0 * wall) * (24.0 - 2.0 * wall) * (16.0 - wall);
expect(tray, #{ check: "clean", solids: 1, volume: [v, 0.0001] });
let port = box(frame([14.0, -1.0, sill], up, right), 12.0, 7.0, 6.0);
let below = if sill < wall { wall - sill } else { 0.0 };
let height = if sill > 10.0 { 16.0 - sill } else { 6.0 };
let removed = 12.0 * (6.0 * below + wall * (height - below));
let out = subtract(tray, port);
expect(out, #{ check: "clean", solids: 1, volume: [v - removed, 0.0001] });
show(out);

// Both picks are on the outside of the port. The same edge treatment
// reaches the inside wall at size = wall, even when the head has broken out.
if treatment != "plain" {
    let z = sill + height / 2.0;
    let jambs = edges_at([[14.0, 0.0, z], [26.0, 0.0, z]]);
    let done = if treatment == "round" { round(out, jambs, size) } else { chamfer(out, jambs, size) };
    expect(done, #{ check: "clean", solids: 1 });
    show(done);
}

sweep("lip", #{ sill: [5.0, 12.0], finish: ["round", "chamfer"], size: [0.5, 1.9999, 2.0, 2.0001] });
sweep("sill", #{ sill: [1.0, 1.9999, 2.0, 2.0001, 5.0, 9.9999, 10.0, 10.0001, 14.0] });
gate(#{});
gate(#{ sill: 2.0 });
gate(#{ sill: 12.0, wall: 3.0 });
