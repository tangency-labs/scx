// Written for solidcorex. Apache-2.0.
// #2383. The two lips of the groove on the top face are circles of radii 10 and 14.
// The narrowest lands are 10 - d - 9 at the bore and 18 - (14 + d) at the outside.
// Past d = 1 the inner lip ends at the bore. Past d = 4 the outer lip ends at the
// outside wall as well. A round or chamfer follows each lip up to its ends.
//
// Plain cut, mm^3. At depth h below the top the cutter spans a = 12 - sqrt(4 - h*h)
// to b = 12 + sqrt(4 - h*h). Write L(R,r) for the overlap of two discs with those
// radii and centres d apart. Subtract the integral from h = 0 to 2 of
// L(18,b) - L(9,b) - L(18,a) + L(9,a) from 1944 pi. The figures below use
// h = 2 sin(t), splitting the integral where a circle meets either wall.
// Up to d = 1 the whole lower half of the torus fits, removing 48 pi^2.

describe("eccentric_seal_groove", "A half-round seal groove in a flange opens first into the bore and then through the outside wall. Its lips can be rounded or chamfered.");

let d = param("d", 0.5, #{ min: 0.0, max: 4.5, unit: "mm" });
let rim = choice("rim", "none", ["none", "round", "chamfer"]);

let up = [0.0, 0.0, 1.0];
let x = [1.0, 0.0, 0.0];
let disc = cylinder(frame([0.0, 0.0, 0.0], up, x), 18.0, 8.0);
let bore = cylinder(frame([0.0, 0.0, -1.0], up, x), 9.0, 10.0);
let flange = subtract(disc, bore);
let tool = torus(frame([d, 0.0, 8.0], up, x), 12.0, 2.0);
let cut = subtract(flange, tool);
if d <= 1.0 {
    expect(cut, #{ check: "clean", solids: 1, volume: [1944.0 * pi() - 48.0 * pi() * pi(), 0.00001] });
} else if d == 2.0 {
    expect(cut, #{ check: "clean", solids: 1, volume: [5647.843911842885, 0.00001] });
} else if d == 4.5 {
    expect(cut, #{ check: "clean", solids: 1, volume: [5730.740333055218, 0.00001] });
} else {
    expect(cut, #{ check: "clean", solids: 1 });
}
show(cut);

if rim != "none" {
    // Both lips, including pieces split at a seam. Leave the curves down the walls alone.
    let lips = between(face(disc, "+z"), tool);
    let out = if rim == "round" { round(cut, lips, 0.3) } else { chamfer(cut, lips, 0.3) };
    expect(out, #{ check: "clean", solids: 1 });
    show(out);
}

for offset in [0.5, 2.0, 4.5] {
    for finish in ["none", "round", "chamfer"] {
        gate(#{ d: offset, rim: finish });
    }
}
