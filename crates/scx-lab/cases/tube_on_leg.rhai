// Written for solidcorex. Apache-2.0.
// A user's design (46, 2026-12-26) from its plain values (PF9589): a square tube 20 x 20 x 20 with
// a wall of `wall`, whose lower half is cut away but for an L-shaped leg under the corner (-x, -y).
// The tube's top is rounded `top` (outside and inside in one blend; half the wall makes the rim
// one full round), then every free lower edge, the leg's foot (six) and the tube's
// underside (six), is rounded `r` in one blend.
//
// What the sliders change: the foot and the underside are bands as wide as the wall, rounded
// from both sides. Under half the wall a flat strip stays between the rounds, at half the wall they
// meet and the strip is gone, past it they overlap.
//
// Volume up to half the wall, in closed form: each edge takes k r^2 a mm, k = 1 - pi/4, and with
// c = 5/3 - pi/2 two rounds take c r^3 less where they mitre at an outward corner and pi/4 c r^3 more
// at an inward one, where the ball swings round the sharp upright (a mitre there, SolidCraft's
// choice, takes c r^3 more). The rim has four corners of each kind, the foot five
// outward and one inward, the underside three and one (its other ends stop square on the leg).
// The case opens without them, as a default has to build on both kernels and in both modes: solidcore refuses the
// lower rounds. With the rim alone rounded 2 it builds 3570.123860, where the closed form is 3570.782226 (PF9777).

describe("tube_on_leg", "A square tube standing on an L-shaped leg, the lower edges rounded from both sides of the wall, up to exactly half the wall");

let wall = param("wall", 4.0, #{ min: 2.0, max: 8.0, unit: "mm" });
let top  = param("top", 2.0, #{ min: 0.0, max: 4.0, unit: "mm" });
let r    = param("r", 0.0, #{ min: 0.0, max: 4.0, unit: "mm" });

let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];
let i  = 10.0 - wall;
let outer = box(frame([-10.0, -10.0, 0.0], up, x), 20.0, 20.0, 20.0);
let inner = box(frame([-i, -i, -5.0], up, x), 2.0 * i, 2.0 * i, 30.0);
let right = box(frame([i, -15.0, -5.0], up, x), 20.0, 30.0, 15.0);
let back  = box(frame([-15.0, i, -5.0], up, x), 30.0, 20.0, 15.0);
let body = subtract(subtract(subtract(outer, inner), right), back);
let volume = 10.0 * (400.0 - 4.0 * i * i) + 10.0 * (2.0 * (10.0 + i) * wall - wall * wall);
expect(body, #{ check: "clean", faces: 13, volume: [volume, 0.000001] });
show(body);
let out = body;
let k = 1.0 - pi() / 4.0;
let c = 5.0 / 3.0 - pi() / 2.0;
if top > 0.0 {
    out = round(out, in_plane(body, [0.0, 0.0, 20.0], up), top);
    volume -= k * top * top * (80.0 + 8.0 * i) - 4.0 * k * c * top * top * top;
    if 2.0 * top <= wall { expect(out, #{ check: "clean", volume: [volume, 0.00001] }); } else { expect(out, #{ check: "clean" }); }
    show(out);
}
if r > 0.0 {
    let m = (10.0 + i) / 2.0;
    out = round(out, edges_at([
        [-10.0, -2.0, 0.0], [-2.0, -10.0, 0.0], [-i, 0.0, 0.0], [0.0, -i, 0.0], [-m, i, 0.0], [i, -m, 0.0],
        [0.0, 10.0, 10.0], [10.0, 0.0, 10.0], [-10.0, m, 10.0], [m, -10.0, 10.0], [i, 0.0, 10.0], [0.0, i, 10.0],
    ]), r);
    volume -= k * r * r * (60.0 + 10.0 * i + 4.0 * wall) - (8.0 - pi() / 2.0) * c * r * r * r;
    if 2.0 * r <= wall && 2.0 * top <= wall { expect(out, #{ check: "clean", volume: [volume, 0.00001] }); } else { expect(out, #{ check: "clean" }); }
    show(out);
}
gate(#{});
