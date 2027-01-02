// A block 20 x 40 and beside it one whose front turns out by 45 degrees, under a top that is flat or slopes
// by `s`; the upright inside corner at (20, 0) rounded by 2, and the wall y = 0 moved out by `d` (#5054).
describe("wall_beside_inside_round", "A wall beside a rounded inside corner, moved");
let d = param("d", -1.0, #{ min: -5.0, max: 5.0 });
let s = param("s", 0.0, #{ min: 0.0, max: 1.0 });
let how = choice("how", "push", ["push", "offset"]);
let up = [0.0, 0.0, 1.0];
let at = frame([0.0, 0.0, 0.0], up, [1.0, 0.0, 0.0]);
let q1 = box(at, 20.0, 40.0, 100.0);
let q2 = extruded(at, polygon([[20.0, 0.0], [50.0, -30.0], [50.0, 40.0], [20.0, 40.0]]), 100.0);
let top = [[60.0, 50.0 + 40.0 * s], [-10.0, 50.0 - 30.0 * s]];
let side = extruded(frame([0.0, 100.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]), polygon([[-10.0, 0.0], [60.0, 0.0]] + top), 200.0);
let part = round(intersect(union(q1, q2), side), edges_at([[20.0, 0.0, 25.0]]), 2.0);
let wall = face(q1, "-y");
show(if how == "push" { push(part, wall, d) } else { offset_faces(part, wall, d) });
