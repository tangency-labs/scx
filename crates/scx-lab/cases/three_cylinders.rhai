// Written for solidcorex. Apache-2.0.
// The common part of three equal cylinders of radius `R` along x, y and z (the tricylinder),
// its edges rounded, by one radius or by one that changes along each edge.
//
// Its 24 edges are arcs of the three pairs' crossings. Each runs from a pole, one of the six
// points where two walls touch (such as (R, 0, 0), the walls of the cylinders along y and z),
// to one of the eight corners where all three walls meet (such as (k, k, -k), k = R / sqrt 2).
// At a pole the edge's two faces are tangent, so a round's section has no width there
// whatever its radius: the round closes on the pole.
//
// `edges` one rounds the edge from (R, 0, 0) to (k, k, -k); all rounds the 24 in one blend.
// `law` constant is a ball of `r_pole` everywhere; linear a ball rolling from `r_pole` at the
// pole to `r_corner` at the corner, straight in the edge's length.
//
// Expected: volumes of one edge rounded, by quadrature of the piece between the walls and the
// balls' envelope, no kernel in it (two orders agree to 1e-9), pole then corner radius, with
// the radius read along the edge's length (the truth), then in the edge's own parameter (the
// angle round its cylinders, as scx did before PF5833):
//   2, 1:       585.649919689   585.646879187   (solidcore 585.64955, by length)
//   1, 2:       585.435313239   585.440830051
//   0.2, 0.1:   585.785396925   585.785376603
//   1.01, 1:    585.697485840   585.697464460
//   constant 1: 585.697868247   constant 2: 585.324002039
// The body without a round has volume 8 (2 - sqrt 2) R^3 (585.786437627 at R 5) and
// 12 faces. One round adds one face. A radius that changes is no reason to refuse: a small change
// (0.1 to 0.2) removes less than a constant radius that builds.
//
// All 24, pole then corner radius, the same way with a sphere at each corner, by length and by
// parameter: 2, 1: 582.787836410 and 582.712464606; 1, 2: 580.140849082 and 580.242809781;
// constant 1: 583.954561084; constant 2: 577.803301517.
//
// Known: under Prove a
// radius that changes toward a pole is refused as undecided, its last piece there not proved.

describe("three_cylinders", "The common part of three equal cylinders along x, y and z: one edge or all 24 rounded, by one radius or one that changes from the pole, where the two walls are tangent, to the corner");

let R        = param("R", 5.0, #{ min: 1.0, max: 50.0, unit: "mm" });
let edges    = choice("edges", "none", ["none", "one", "all"]);
let law      = choice("law", "linear", ["constant", "linear"]);
let r_pole   = param("r_pole", 2.0, #{ min: 0.01, max: 10.0, unit: "mm" });
let r_corner = param("r_corner", 1.0, #{ min: 0.01, max: 10.0, unit: "mm" });
let x        = param("x", 0.0, #{ min: 0.0, max: 5000.0, unit: "mm" });

// long enough that no end plane meets the common part
let long = 4.0 * R;
let a = cylinder(frame([x - long / 2.0, 0.0, 0.0], [1.0, 0.0, 0.0]), R, long);
let b = cylinder(frame([x, -long / 2.0, 0.0], [0.0, 1.0, 0.0]), R, long);
let c = cylinder(frame([x, 0.0, -long / 2.0], [0.0, 0.0, 1.0]), R, long);
let body = intersect(intersect(a, b), c);
expect(body, #{ check: "clean", faces: 12, edges: 24, vertices: 14 });
show(body);

if edges != "none" {
    // of the eight edges between the walls along y and z, those at +x, then at +y, then at -z;
    // the planes stand a little outside the pole, which all of its edges share
    let near = R / 100.0;
    let picks = if edges == "all" {
        [between(a, b), between(b, c), between(a, c)]
    } else {
        let right = on_side(between(b, c), [x + R / 2.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
        let front = on_side(right, [x, -near, 0.0], [0.0, 1.0, 0.0]);
        [on_side(front, [x, 0.0, near], [0.0, 0.0, -1.0])]
    };
    let k = R / sqrt(2.0);
    let out = if law == "constant" {
        round(body, picks, r_pole)
    } else if edges == "one" {
        // the law given from the corner: the same rounds, and the end solidcore builds it from
        round(body, picks, r_corner, #{ law: [[1.0, r_pole]], start: [x + k, k, -k] })
    } else {
        // every pole is nearer the middle than any corner, so each edge's law starts at its pole
        round(body, picks, r_pole, #{ law: [[1.0, r_corner]], start: [x, 0.0, 0.0], each: true })
    };
    if edges == "one" {
        expect(out, #{ check: "clean", faces: 13 });
    } else {
        expect(out, #{ check: "clean" });
    }
    show(out);
}

sweep("grid", #{
    edges: ["one", "all"],
    law: ["constant", "linear"],
    r_pole: [0.1, 0.2, 1.0, 2.0],
    r_corner: [0.1, 0.2, 1.0, 2.0],
});

gate(#{ edges: "one", law: "linear", r_pole: 2.0, r_corner: 1.0 });
gate(#{ edges: "one", law: "linear", r_pole: 1.0, r_corner: 2.0 });
gate(#{ edges: "all", law: "linear", r_pole: 2.0, r_corner: 1.0 });
gate(#{ edges: "all", law: "linear", r_pole: 1.0, r_corner: 2.0 });
gate(#{ edges: "all", law: "constant", r_pole: 1.0 });
