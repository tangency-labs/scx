// Written for solidcorex. Apache-2.0.
// A user's design (50, 2026-12-26) from its plain values (PF9589): a hollow ball of radius 10 with a
// wall of `wall`, a window cut through it, a wedge from the centre with its sides through
// (+-6, 8) in the x, z plane, 12 along y, and every edge of the window rounded `r` in one blend.
// The ball's pole lies in the window and its seam reaches the window's side.
//
// What the sliders change: the window's four walls are strips as wide as the shell, rounded
// from the outside and from the inside. Under half the wall a flat strip stays, at half the wall
// the two rounds meet and make the rim one full round, past it they overlap.
// The body: 4/3 pi (10^3 - q^3) - 12 asin(3/5) (10^2 - q^2), q = 10 - wall.
// At half the wall (wall 2, r 1) the rounded body is every point within 1 of a patch of the sphere of
// radius 9, so its volume is the shell over the patch and half a tube along the patch's border (the
// border's turning by Gauss and Bonnet): 1734.390231384.
// The case opens without them, as a default has to build on both kernels and in both modes: Prove takes minutes over the rounds.

describe("ball_shell_window", "A hollow ball with a window through its shell, every edge of the window rounded, up to exactly half the wall");

let wall = param("wall", 2.0, #{ min: 1.0, max: 4.0, unit: "mm" });
let r    = param("r", 0.0, #{ min: 0.0, max: 2.0, unit: "mm" });

let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];
let at = frame([0.0, 0.0, 0.0], up, x);
let ball = sphere(at, 10.0);
let hollow = subtract(ball, sphere(at, 10.0 - wall));
// the wedge in the x, z plane, pulled along y
let window = extruded(frame([0.0, 6.0, 0.0], [0.0, -1.0, 0.0], x), polygon([[0.0, 0.0], [12.0, 16.0], [-12.0, 16.0]]), 12.0);
let body = subtract(hollow, window);
let q = 10.0 - wall;
let volume = 4.0 / 3.0 * pi() * (1000.0 - q * q * q) - 12.0 * asin(0.6) * (100.0 - q * q);
expect(body, #{ check: "clean", faces: 6, volume: [volume, 0.00001] });
show(body);
if r > 0.0 {
    let out = round(body, [convex(window), concave(window)], r);
    if wall == 2.0 && r == 1.0 {
        expect(out, #{ check: "clean", volume: [1734.390231384, 0.00001] });
    } else {
        expect(out, #{ check: "clean" });
    }
    show(out);
}
gate(#{});
