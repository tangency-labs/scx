// Written for solidcorex. Apache-2.0.
// A 20 mm cube, its top front edge rounded `front_r` (or left sharp), with a 10 x 10 column
// standing at its front left corner from z 10 to z 30. The column's free upright edge, at
// (10, 10), is rounded or chamfered `d` (PF6353, PF7133).
//
// The column's side x = 10 goes on below the cube's top, down to the cube's round. A blend
// whose rail passes the side's foot, at `front_r` from the front, goes on down with it:
// - d <= 10 - front_r: the blend ends on the cube's top;
// - past that, up to 10 where it takes the side whole: it ends on the top and then on the round.
//
// Volumes, F = front_r and h = max(d - (10 - F), 0), the chamfer's setback past the foot:
// - the body: 9000 - 10 F^2 (1 - pi / 4);
// - the chamfer takes off 5 d^2 and the wedge under the cube's top,
//   int_0^h (h - u) (F - sqrt(F^2 - u^2)) du, in closed form with s = sqrt(F^2 - h^2):
//   F h^2 / 2 - h (h s + F^2 asin(h / F)) / 2 + (F^3 - s^3) / 3.
// With the front sharp the chamfer takes off 5 d^2 at every size.
//
// The viewer opens at d 1, the largest chamfer here the pin builds.

describe("column_on_round", "A column standing beside a cube's rounded front edge, its free upright edge blended: the blend goes on down past the cube's top to the round");

let d = param("d", 1.0, #{ min: 0.25, max: 10.0, unit: "mm" });
let front_r = param("front_r", 9.0, #{ min: 2.0, max: 9.5, unit: "mm" });
let front = choice("front", "rounded", ["rounded", "sharp"]);
let blend = choice("blend", "chamfer", ["none", "round", "chamfer"]);

let up = [0.0, 0.0, 1.0];
let across = [1.0, 0.0, 0.0];
let cube = box(frame([0.0, 0.0, 0.0], up, across), 20.0, 20.0, 20.0);
let base = if front == "rounded" {
    round(cube, between(face(cube, "+z"), face(cube, "-y")), front_r)
} else {
    cube
};
let column = box(frame([0.0, 0.0, 10.0], up, across), 10.0, 10.0, 20.0);
let body = union(base, column);
expect(body, #{ check: "clean" });
show(body);

if blend != "none" {
    let edge = between(face(column, "+x"), face(column, "+y"));
    let out = if blend == "round" { round(body, edge, d) } else { chamfer(body, edge, d) };
    expect(out, #{ check: "clean" });
    show(out);
}

sweep("size", #{ d: [0.5, 1.0, 1.01, 2.0, 5.0, 9.0, 9.9999, 10.0], blend: ["chamfer", "round"], front: ["rounded", "sharp"] });

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{});
gate(#{ d: 9.0 });
gate(#{ d: 10.0 });
