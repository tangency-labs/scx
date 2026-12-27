// Written for solidcorex. Apache-2.0.
// Acid test 9, stages 1 to 6 (PF7689, PF9590); the point `final` is the whole test. The shape is from the CAD acid tests of
// github.com/theironchef/cad-acid-tests (Apache-2.0), made here again from its plain dimensions.
//
// The shape: a loft with straight rulings from a 40 by 40 square at z 0 to the same square turned
// 45 degrees at z 100, corner to corner: four twisted walls.
//   top, bot  the radius of a round on the loft's own edges at z 100 and at z 0, in that order,
//           before the bore and the sphere; 0 for none (as in concave_square_loft; PF8142).
//   bore    a cylinder r 18.47 along z, right through.
//   sphere  the body cut to a sphere r 55 about (0, 0, 50), which takes the eight corners off.
//   rounds  1 on every edge between the sphere and a wall (sixteen).
//   shell   a wall of `wall` inside the faces, the top (z 100) open.
//   halves  the shelled body cut by the upright plane x = y, both sides kept.
//
// Row PF7689 had two causes, the rounds and the bore. Each alone,
// and both together, the shell builds now.
//
// Truth: volumes after the shell (1), derived from the dimensions, no kernel in it: the void is
// every point 1 or more inside each face that stays, by the distance to the twisted walls. Where
// the rounds end is left out (they take 14.815 in all), hence the allowance of 2 with them.
//   loft                          16289.701 +- 0.05
//   loft + sphere                 16295.983 +- 0.1
//   loft + sphere + rounds        16281.168 +- 2     (refused before PF7689: the rounds)
//   loft + bore + sphere          20912.214 +- 0.1   (refused before PF7689: the bore)
//   all                           20897.399 +- 2     (refused before PF7689; the acid test's own stage 5)
//   each of its halves            10448.700 +- 1     (half a turn about z takes one to the other)
//
// Truth of the loft's own rounds, no shell: 144379.028330 less 39.285987 for r 1 at either end
// (154.850911 for r 2): the ball's path along each twisted wall, and the wall's section less the
// round's integrated over the height. The two ends are one shape, seen from either side. The rounds
// at z 0 go in a shell no thinner than they are (PF7689, PF9145).

describe("acid_9_twisted_loft", "Acid test 9: a square lofted to a turned square, bored, cut to a sphere, the sphere's edges rounded, shelled from the top. Fails today: with rounds or bore and nurbs on (PF7836)");

let bore   = choice("bore", "no", ["no", "yes"]);
let ball   = choice("ball", "no", ["yes", "no"]);
let rounds = choice("rounds", "no", ["yes", "no"]);     // on the sphere's edges, so with it only
let wall   = param("wall", 1.0, #{ min: 0.0, max: 3.0, unit: "mm" });   // 0: no shell
let halves = choice("halves", "no", ["no", "yes"]);     // with a wall
let top    = param("top", 0.0, #{ min: 0.0, max: 2.0, unit: "mm" });   // the loft's edges at z 100
let bot    = param("bot", 0.0, #{ min: 0.0, max: 2.0, unit: "mm" });   // the loft's edges at z 0

let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];

// corner k of the square at z 0, and the corner of the square at z 100 it is lofted to
let lower = [];
let upper = [];
for k in 0..4 {
    let r = 20.0 * sqrt(2.0);
    lower.push([20.0 * [1.0, -1.0, -1.0, 1.0][k], 20.0 * [1.0, 1.0, -1.0, -1.0][k]]);
    upper.push([r * [0.0, -1.0, 0.0, 1.0][k], r * [1.0, 0.0, -1.0, 0.0][k]]);
}
let out = loft(frame([0.0, 0.0, 0.0], up, x), polygon(lower), frame([0.0, 0.0, 100.0], up, x), polygon(upper));
if top > 0.0 {
    out = round(out, in_plane(out, [0.0, 0.0, 100.0], up), top);
    expect(out, #{ check: "clean" });
}
if bot > 0.0 {
    out = round(out, in_plane(out, [0.0, 0.0, 0.0], up), bot);
    expect(out, #{ check: "clean" });
}
if bore == "yes" {
    out = subtract(out, cylinder(frame([0.0, 0.0, -1.0], up, x), 18.47, 102.0));
}
if ball == "yes" {
    out = intersect(out, sphere(frame([0.0, 0.0, 50.0], up, x), 55.0));
}
expect(out, #{ check: "clean" });
show(out);

if ball == "yes" && rounds == "yes" {
    // on each wall the rulings 1%, 2% and 98% along it, where they cross the sphere: with p the
    // ruling's foot and d its run, |p + t d - (0, 0, 50)|^2 = 55^2 at two t
    let picks = [];
    for k in 0..4 {
        let j = (k + 1) % 4;
        // 1% too: the sphere's seam parts one of the edges in scx at 1.7%, and the short piece
        // is picked with it
        for u in [0.01, 0.02, 0.98] {
            let px = lower[k][0] + u * (lower[j][0] - lower[k][0]);
            let py = lower[k][1] + u * (lower[j][1] - lower[k][1]);
            let dx = upper[k][0] + u * (upper[j][0] - upper[k][0]) - px;
            let dy = upper[k][1] + u * (upper[j][1] - upper[k][1]) - py;
            let a = dx * dx + dy * dy + 10000.0;
            let b = px * dx + py * dy - 5000.0;
            let c = px * px + py * py + 2500.0 - 3025.0;
            let root = sqrt(b * b - a * c);
            for t in [(-b - root) / a, (-b + root) / a] {
                picks.push([px + t * dx, py + t * dy, 100.0 * t]);
            }
        }
    }
    out = round(out, edges_at(picks), 1.0);
    expect(out, #{ check: "clean" });
    show(out);
}
if wall > 0.0 {
    // PF7836: scx refuses here with nurbs on and the bore or the rounds.
    out = shell(out, [[0.0, 22.0, 100.0]], wall);
    let whole = bore == "yes" && ball == "yes" && rounds == "yes" && wall == 1.0 && top == 0.0 && bot == 0.0;
    expect(out, if whole { #{ check: "clean", solids: 1, volume: [20897.399, 2.0] } } else { #{ check: "clean" } });
    show(out);
    if halves == "yes" {
        let s = sqrt(0.5);
        let cut = sheet(frame([-60.0 * s, -60.0 * s, -10.0], [s, s, 0.0], [-s, s, 0.0]), line(120.0), 120.0);
        let made = [];
        // each side by a point in its wall, near a corner of the section at z 10
        for at in [[-20.429, 17.655, 10.0], [20.429, -17.655, 10.0]] {
            let part = split(out, cut, at);
            expect(part, if whole { #{ check: "clean", solids: 1, volume: [10448.700, 1.0] } } else { #{ check: "clean", solids: 1 } });
            made.push(part);
        }
        out = bodies(made);
        expect(out, #{ check: "clean", solids: 2 });
        show(out);
    }
}

sweep("features", #{ bore: ["no", "yes"], ball: ["yes", "no"], rounds: ["yes", "no"] });
sweep("wall", #{ ball: ["yes"], rounds: ["yes"], wall: [0.5, 0.9, 1.1, 2.0] });
sweep("rims", #{ top: [0.0, 1.0, 2.0], bot: [0.0, 1.0, 2.0], wall: [0.0, 1.0] });

gate(#{ });
gate(#{ ball: "yes", rounds: "yes" });
gate(#{ bore: "yes", ball: "yes" });
gate(#{ bore: "yes", ball: "yes", rounds: "yes" });
gate(#{ bore: "yes", ball: "yes", rounds: "yes", halves: "yes" });
gate(#{ ball: "yes" });
gate(#{ bore: "yes", ball: "yes", rounds: "yes", wall: 0.0 });
gate(#{ top: 1.0, bot: 1.0, wall: 0.0 });              // the loft's own rims (PF8142)
