// Written for solidcorex. Apache-2.0.
// A block 20 x 20 x 12 stepped down to z = 6 for x > 8, with a round pocket (radius a, axis at
// (8 - d, 10), floor at z = 2) sunk across the step's floor edge, so the pocket parts that edge
// in two. Both spans are rounded at once with radius r (PF5115, the shape of
// tangency-labs/solidcraft#20515 in planes).
//
// The pocket reaches a - d past the step's wall:
// - r < a - d: each span's round ends on the pocket's wall (two round faces);
// - r > a - d: the round runs on past the pocket, one face with a bite out of its wall side;
// - r = a - d: the round's foot line touches the pocket's wall.
//
// Expected (one closed form for every r): the whole edge rounded, less the pocket. The round
// adds (1 - pi/4) r^2 20, less what of it stands in the pocket; tests/step_edge_pocket.rs.
//
// `feature` puts something else on the floor beside the wall, whole in the strip the blend fills,
// and `lean` is the wall's angle to the floor (PF8695, PF8696):
//   "hole": radius a, its axis `off` from the wall's foot, through the floor and up to `high`
//           over it, so under a wall that leans over it (lean < 90) it may cut into the wall too;
//   "bored pin": radius a, `high` over the floor, with two bores of radius 0.3 a through it and
//           the block, their axes a / 2 either side of the pin's along the foot.
// Expected: the whole blend, less all of it straight over a hole's mouth, less what of it the
// pin stands in.
//
// `feature` "slot" cuts a slot in the floor in place of the pocket, 2 a wide about y = 10, from
// the step's wall to d off it, down to z = 2 (PF7443). Where r > d the round of both spans runs
// across past the slot's far end, one face. Expected (the wall upright; one closed form for every
// r): the whole edge rounded, less what of it stands over the slot, 2 a times the integral over u in
// [0, min(d, r)] of r - sqrt(r^2 - (r - u)^2). With a = 1.3, d = 0.5, r = 1 the stepped block less
// the slot is 4800 - 1440 - 0.5 x 2.6 x 4 = 3354.8, the round adds 20 (1 - pi/4)
// - 2.6 (0.5 - pi/6 + sqrt(3)/8) = 3.790477036, and that is 3358.590477036. Two rounds that end
// square at the slot add 17.4 (1 - pi/4), which gives 3358.534072. With `spans` "one" the round
// stops square at the slot, y = 10 - a. At d = 0 there is no slot and the edge is whole; under a
// wall that leans over the floor the slot is cut in the floor alone.
//
// `spans` "one" rounds the first span alone (PF7443): the round ends on the pocket's wall, and the
// part of it that passes beside the pocket in one flat face through the pocket's axis, y = 10;
// the other span stays sharp. It adds the integral over u in [0, r] (u off the step's wall) of
// (r - sqrt(r^2 - (r - u)^2)) (10 - sqrt(max(0, a^2 - (d + u)^2))).

describe("step_edge_pocket", "A step's floor edge parted by a round pocket, both spans or one rounded: ending on the pocket's wall or running on past it; or a hole or a bored pin on the floor, the wall leaning");

let a = param("a", 1.3, #{ min: 0.5, max: 4.0, unit: "mm" });
let d = param("d", 1.0, #{ min: 0.0, max: 3.0, unit: "mm" });
let r = param("r", 0.6, #{ min: 0.1, max: 4.0, unit: "mm" });
let blend = choice("blend", "round", ["none", "round", "chamfer"]);
let feature = choice("feature", "pocket", ["pocket", "slot", "hole", "bored pin"]);
let lean = param("lean", 90.0, #{ min: 40.0, max: 130.0, unit: "deg" });
let off  = param("off", 1.25, #{ min: 0.5, max: 5.0, unit: "mm" });
let high = param("high", 1.0, #{ min: 0.02, max: 5.0, unit: "mm" });
let spans = choice("spans", "both", ["both", "one"]);

let up = [0.0, 0.0, 1.0];
let across = [1.0, 0.0, 0.0];
let block = box(frame([0.0, 0.0, 0.0], up, across), 20.0, 20.0, 12.0);
let step = if lean == 90.0 {
    box(frame([8.0, -1.0, 6.0], up, across), 13.0, 22.0, 7.0)
} else {
    let top = 8.0 + 7.0 * cos_deg(lean) / sin_deg(lean);
    extruded(frame([0.0, 21.0, 0.0], [0.0, -1.0, 0.0], across),
        polygon([[8.0, 6.0], [21.0, 6.0], [21.0, 13.0], [top, 13.0]]), 22.0)
};
let body = subtract(block, step);
let at = 8.0 + off;
if feature == "pocket" {
    body = subtract(body, cylinder(frame([8.0 - d, 10.0, 2.0], up, across), a, 11.0));
} else if feature == "slot" {
    if d > 0.0 {
        let deep = if lean < 90.0 { 4.0 } else { 11.0 };
        body = subtract(body, box(frame([8.0, 10.0 - a, 2.0], up, across), d, 2.0 * a, deep));
    }
} else if feature == "hole" {
    body = subtract(body, cylinder(frame([at, 10.0, -1.0], up, across), a, 7.0 + high));
} else {
    body = union(body, cylinder(frame([at, 10.0, 5.0], up, across), a, 1.0 + high));
    for y in [10.0 - a / 2.0, 10.0 + a / 2.0] {
        body = subtract(body, cylinder(frame([at, y, -1.0], up, across), 0.3 * a, 8.0 + high));
    }
}
// a pocket wider than d parts the step's wall and its floor edge
if feature == "pocket" && lean == 90.0 && a > d + 0.001 {
    expect(body, #{ check: "clean", faces: 11 });
} else {
    expect(body, #{ check: "clean" });
}
show(body);

if blend != "none" {
    let foot = if feature == "slot" && d > 0.0 && spans == "both" {
        edges_at([[8.0, 4.0, 6.0], [8.0, 16.0, 6.0]])
    } else if feature == "slot" {
        edges_at([[8.0, 4.0, 6.0]])
    } else if feature == "pocket" && lean == 90.0 && spans == "one" {
        edges_at([[8.0, 4.0, 6.0]])
    } else if feature == "pocket" && lean == 90.0 {
        between(face(step, "-x"), face(step, "-z"))
    } else {
        edges_at([[8.0, 1.0, 6.0]])
    };
    let out = if blend == "round" { round(body, foot, r) } else { chamfer(body, foot, r) };
    expect(out, #{ check: "clean" });
    show(out);
}

sweep("size", #{ r: [0.1, 0.2, 0.25, 0.29, 0.3, 0.31, 0.6, 1.0, 2.0, 4.0] });
sweep("grid", #{ a: [1.3, 2.5, 4.0], d: [0.0, 1.0], r: [0.25, 0.6, 1.0, 2.0] });

// The points proposed for pinning: each is pinned only once a person approves its body in
// the viewer (`scx-lab record`).
gate(#{ blend: "none" });
gate(#{});
gate(#{ r: 0.25 });
gate(#{ r: 1.0 });
gate(#{ feature: "hole", a: 0.5, lean: 50.0, blend: "chamfer", r: 2.0 });
gate(#{ feature: "bored pin", a: 0.6, lean: 110.0, off: 1.85, high: 0.05, r: 3.6 });
gate(#{ r: 1.0, spans: "one" });
gate(#{ feature: "slot", d: 0.5, r: 1.0 });
