// Written for solidcorex. Apache-2.0.
// A split bushing or a blind radial keyway. The cutter occupies x >= stop_x,
// |y| <= 3. It first touches the outside at 12 and first opens the bore at 8.
// At sqrt(55) its two corners leave the bore wall entirely. Only the seam
// moves with clock, never the material. The seam at zero runs down the cut.
//
// Integrate sqrt(r^2 - y^2) - stop_x from -h to h in each disk separately.
// Before both corners enter, h is the half chord. Afterwards h is 3.
describe("keyed_bushing", "Slide a keyway through a sleeve wall and turn the two cylindrical seams past its corners");

let stop_x = param("stop_x", 10.0, #{ min: 6.0, max: 13.0, unit: "mm" });
let clock = param("clock", 0.0, #{ min: -180.0, max: 180.0, unit: "deg" });
let up = [0.0, 0.0, 1.0];
let seam = [cos_deg(clock), sin_deg(clock), 0.0];
let stock = cylinder(frame([0.0, 0.0, 0.0], up, seam), 12.0, 20.0);
let bore = cylinder(frame([0.0, 0.0, -1.0], up, seam), 8.0, 22.0);
let tool = box(frame([stop_x, -3.0, -1.0], up, [1.0, 0.0, 0.0]), 8.0, 6.0, 22.0);
let slot = |r| {
    if stop_x >= r {
        0.0
    } else {
        let chord = sqrt(r * r - stop_x * stop_x);
        let h = if chord < 3.0 { chord } else { 3.0 };
        r * r * asin(h / r) + h * (sqrt(r * r - h * h) - 2.0 * stop_x)
    }
};
let v = 20.0 * (80.0 * pi() - slot.call(12.0) + slot.call(8.0));
let out = subtract(subtract(stock, bore), tool);
// Exactly 8 leaves a line of zero thickness. Probe it, but do not
// prescribe a clean manifold there or count a refusal as a pass.
if stop_x != 8.0 {
    expect(out, #{ check: "clean", solids: 1, volume: [v, 0.0001] });
}
show(out);

sweep("breakthrough", #{ stop_x: [6.0, 7.9999, 8.0, 8.0001, 10.0, 11.9999, 12.0, 13.0], clock: [0.0, 90.0] });
gate(#{});
gate(#{ stop_x: 6.0, clock: 90.0 });
