// Written for solidcorex. Apache-2.0.
// A cross slot through the full 2 mm length of a rail. A longer rail with the same
// short cutter would leave a bridge beyond the slot even when the cutter passes
// through the base. The crown is one spline through (6,2), (3,3) and (0,2).
//
// Write s = |x - 3|. The natural cubic is y(s) = 3 - s²/6 + s³/54.
// Stock volume: 4 integral from 0 to 3 of y(s) ds = 31.5 mm³.
// The sharp slot removes 4 integral from 0 to 1 of max(0, y(s) - max(0,h)) ds.
// The factor 4 counts both halves of the section and the length of the rail.
// Just above h = 0 the base joins, at y(1) the straight walls vanish and at
// y(0) the cutter clears the crown. The exact contacts are in tests/spline_rail.rs.
//
// For a round, move the crown in along its normal by 0.1 until the offset meets
// the line 0.1 inside the wall or floor. This gives the centre of the tangent
// circle. For a chamfer, walk 0.1 along each support from the corner (arc length
// on the crown). Join the feet by a chord. Integrating the new outline in place
// of the corner gives these remaining volumes in mm³, independent of SCX.
//
//      h       sharp           round           chamfer
//   -0.1   19.703703704    19.687306532    19.684422482
//    0.5   21.703703704    21.687306532    21.684422482
//   2.95   31.425193134    31.425184824    31.421491201
//
// At all three heights SCX builds each finish. Prove still owes ChamferAlong
// for each chamfer. Sample reports sampling obligations for all nine points.

describe("spline_rail", "A cross slot in a spline-crowned rail, with a sharp, rounded or chamfered rim");

let h = param("h", 0.5, #{ min: -0.1, max: 3.1, unit: "mm" });
let rim = choice("rim", "sharp", ["sharp", "round", "chamfer"]);

let z = [0.0, 0.0, 1.0];
let x = [1.0, 0.0, 0.0];
let corners = [[0.0, 2.0], [0.0, 0.0], [6.0, 0.0], [6.0, 2.0]];
let section = spline_polygon(corners, [[3.0, 3.0]]);
let rail = extruded(frame([0.0, 0.0, 0.0], z, x), section, 2.0);
let cutter = box(frame([2.0, h, -1.0], z, x), 2.0, 6.0, 4.0);
let cut = subtract(rail, cutter);
let wall = 77.0 / 27.0;
let pieces = if h <= 0.0 { 2 } else { 1 };
let faces = if h <= 0.0 { 12 } else if h < wall { 10 } else if h < 3.0 { 8 } else { 6 };
expect(cut, #{ check: "clean", solids: pieces, faces: faces });
show(cut);

if rim != "sharp" && h < 3.0 {
    // Pick only the two edges where the tool meets the crown. With walls they
    // are wholly above the midpoint of each wall. Without walls the other two
    // edges of the cut cross x = 3 on the end faces.
    let joint = between(rail, cutter);
    let edges = if h < wall {
        [on_side(joint, [0.0, (wall + h) / 2.0, 0.0], [0.0, 1.0, 0.0])]
    } else {
        let middle = [3.0, 0.0, 0.0];
        [on_side(joint, middle, x), on_side(joint, middle, [-1.0, 0.0, 0.0])]
    };
    let out = if rim == "round" { round(cut, edges, 0.1) } else { chamfer(cut, edges, 0.1) };
    expect(out, #{ check: "clean", solids: pieces });
    show(out);
}

sweep("slot", #{ h: [-0.1, 0.5, 2.95], rim: ["sharp", "round", "chamfer"] });

for finish in ["sharp", "round", "chamfer"] {
    // Two pieces.
    gate(#{ h: -0.1, rim: finish });
    // One piece with two straight slot walls.
    gate(#{ h: 0.5, rim: finish });
    // Only the crown is cut.
    gate(#{ h: 2.95, rim: finish });
}
