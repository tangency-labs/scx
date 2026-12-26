// Written for solidcorex. Apache-2.0.
// A cube of side 2a (a = 10) centred on the origin intersected with a ball of radius R, its centre
// at (x, y, z) (the origin by default). The arcs where the ball cuts the cube's faces are rounded or
// chamfered; `edges` all takes the cube's own remaining edges too, in the same blend.
//
// Centred (x = y = z = 0), the shape turns on R against a sqrt 2 = 14.142, the distance to the
// middle of a cube edge:
//   R > a sqrt 2   each corner is cut off by a spherical triangle whose three arcs meet the cube's
//                  edges: 24 arcs, 14 faces. Each blend ends where its arc meets a sharp cube edge
//                  (a blend ending on a convex edge it crosses: a coverage guard, row PF5977, from
//                  Brett's picks of 12-19). As R falls the triangles grow and the cube edges left
//                  between them, 2 sqrt(R^2 - 2 a^2) long, shrink.
//   R = a sqrt 2   a touch: the cube edges have shrunk to their middles, 12 vertices where two of
//                  the faces' circles touch and four arcs meet: still 24 arcs and 14 faces, a proper
//                  solid (it is convex) that both kernels build. No cube edge is left to pick, so
//                  the rounds of two faces meet in a sharp line, as they do below (Blends that
//                  run into each other, below): 20 faces. The pin rolls the ball from one cube
//                  face to the next over each touch instead, 12 cylinders and 24 ball corners
//                  too many, 74 faces (docs/12 pin-round-at-the-arcs-touch-refused).
//   R < a sqrt 2   the triangles have merged: one sphere face with 6 whole circles, 7 faces, none of
//                  the cube's own edges left (so `edges` all is the same as arcs). Down to R = a, where
//                  the ball would only touch the faces.
// The 14 faces and 12 vertices are expected at a sqrt 2 itself, the nearest number to it. Within
// 1e-5 mm of it, above or below, only a clean body is: 5e-7 above, each cube edge left is already
// 0.0075 mm long and scx keeps it (24 vertices); 5e-7 below, the circles are nearer each other than
// a vertex is wide and both kernels let them touch (12 vertices).
//
// `edges` all takes the cube edges that are in the unblended body, by the faces they came from and
// their bend, never by the distances above: the pick stays whole on both sides of a touch.
//
// Off centre, each cube face, edge and corner is cut or not by its own distance from the ball's
// centre, d = a - x for the face +x and so on, the root sum of squares for an edge or a corner:
//   face    d >= R    the ball does not reach it: no face there;
//   edge    d >= R    the ball cut it away whole; else a part of it, or all, is left;
//   corner  d <  R    inside the ball: left sharp, no triangle there.
// The centre stays in the cube (each offset at most a), so something is always left. The number of
// sphere faces follows from the caps the cube's planes cut off the sphere: with N caps, P pairs of
// them overlapping (the edges left), T triples (the corners left) and C groups of caps joined by
// overlaps, the sphere keeps 1 + C - N + P - T pieces (Alexander duality on the sphere; every
// overlap of caps is one disc). 14 faces and 7 above are 6 + 8 and 6 + 1.
//
// Blends that run into each other with no picked edge between them meet in a sharp line, each cut
// where it meets the next (Brett's decision D97 for rounds with every edge picked; an edge left
// unpicked between them gives the same). So the shape is continuous in R and s through the touch
// from the smaller sizes, and at the touch and below it `edges` all and arcs are one body. By
// symmetry the line lies in the plane midway between the two cube faces, which gives the volume
// for any R and s (tests/ext.rs). Just above the touch `edges` all is another shape: the cube
// edges are there and picked, so they are rounded, however short.
//
// Expected after a blend: the face count only where it is derived, else a clean body.
//   Centred, R > a sqrt 2, the arcs alone: 38 faces while some of each cube edge stays sharp, i.e.
//   while the blend's edge line on a cube face has a radius above a: sqrt((R - s)^2 - (a - s)^2)
//   rounded, sqrt(R^2 - a^2) - s chamfered. Past that the blends from the two ends of a cube edge
//   use it up and are to meet in a sharp line (R 14.2, round 1.5: row PF6404).
//   Centred, R < a sqrt 2: 6 whole rings, 13 faces, while the rings' edge lines on the ball stay
//   apart: s up to 0.343 rounded and 0.143 chamfered at R 14; past that neighbouring rings cross
//   and meet in a sharp line (row PF7129; the pin refuses): 20 faces, 12 once nothing is left of
//   the ball. While they stay apart 13 faces and 21 edges are expected: where the ball's seam
//   crosses a circle the ring is still one face (row PF7158, Brett's report 3a967623). By edges:
//   two edge lines and a seam for each ring, one more where the ball's seam ends on an edge line,
//   and that seam in two pieces. The pin keeps more (16 faces, 29 edges, the same solid; docs/12
//   seam-split-blend-face).
//   Off centre: a clean body only. The arcs beside a cube edge left sharp are then at unequal
//   distances from the ball's centre, so their two blends end at different points of the edge.
// The pin is the reference (scx and the pin agree to 1e-9 at R 15: round 0.5/1/2
// 7899.542408 / 7895.887372 / 7880.336833, chamfer 0.5/1 7885.028941 / 7838.932004, 38 faces).
// With `edges` all, the ball that rounds a corner rests on the three cube faces from
// R = s + sqrt 3 (a - s) up (16.588457 at round 1): the ball's patch there is a point, then gone,
// and the body is the plain rounded cube (row PF8547; the pin refuses).
// Past the size that uses the cube edges up the pin refuses (docs/12
// pin-ball-rim-arcs-blend-stops-at-the-used-up-edge) and scx builds each circle's blend whole, the
// six meeting in sharp creases: R 14.2 round 1.5 is 7720.732413, R 15 chamfer 2 (past 1.18) is
// 7652.154259 (row PF6404, by integration).

describe("box_sphere_cap", "Cube intersected with a sphere, centred or offset; the arcs where the sphere cuts the cube's faces rounded or chamfered");

let R     = param("R", 15.0, #{ min: 10.5, max: 17.0, unit: "mm" });
let x     = param("x", 0.0, #{ min: -10.0, max: 10.0, unit: "mm" });
let y     = param("y", 0.0, #{ min: -10.0, max: 10.0, unit: "mm" });
let z     = param("z", 0.0, #{ min: -10.0, max: 10.0, unit: "mm" });
let s     = param("s", 1.0, #{ min: 0.1, max: 2.5, unit: "mm" });
let blend = choice("blend", "round", ["none", "round", "chamfer"]);
let edges = choice("edges", "arcs", ["arcs", "all"]);
const A = 10.0;
// a distance this near R is a touch, whose faces are not counted (mm): it decides what is
// expected, never which edges are picked
const TOUCH = 0.00001;

// Each cube face's distance from the ball's centre: -x, +x, -y, +y, -z, +z.
let dist = [A + x, A - x, A + y, A - y, A + z, A - z];

// The faces, edges and corners the ball leaves, and the groups its caps make (each cap's
// group is its least member's number once every overlap has joined two).
let touch = false;
let group = [0, 1, 2, 3, 4, 5];
let caps = 0;
let left = 0;
let corners = 0;
for i in 0..6 {
    let di = dist[i];
    if di > R - TOUCH && di < R + TOUCH { touch = true; }
    if di < R { caps += 1; }
    // the faces j on another axis, each pair once
    for j in (i / 2 * 2 + 2)..6 {
        let dj = dist[j];
        let dij = hypot(di, dj);
        if dij > R - TOUCH && dij < R + TOUCH {
            touch = true;
        } else if dij < R {
            left += 1;
            let gone = if group[i] > group[j] { group[i] } else { group[j] };
            let kept = if group[i] > group[j] { group[j] } else { group[i] };
            for m in 0..6 {
                if group[m] == gone { group[m] = kept; }
            }
        }
        for k in (j / 2 * 2 + 2)..6 {
            let dijk = hypot(dij, dist[k]);
            if dijk > R - TOUCH && dijk < R + TOUCH { touch = true; }
            if dijk < R { corners += 1; }
        }
    }
}
let groups = 0;
for i in 0..6 {
    if dist[i] < R && group[i] == i { groups += 1; }
}
let pieces = 1 + groups - caps + left - corners;

let cube = box(frame([-A, -A, -A], [0.0, 0.0, 1.0]), 2.0 * A, 2.0 * A, 2.0 * A);
let ball = sphere(frame([x, y, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), R);
let body = intersect(cube, ball);
let centred = x == 0.0 && y == 0.0 && z == 0.0;
let middle = A * sqrt(2.0);
if centred && R == middle {
    // the touch at the middles of the cube's edges, at the nearest R there is to it (header);
    // a little above or below it, a clean body only
    expect(body, #{ check: "clean", faces: 14, vertices: 12 });
} else if touch {
    expect(body, #{ check: "clean" });
} else {
    expect(body, #{ check: "clean", faces: caps + pieces });
}
show(body);

if blend != "none" {
    let js = [between(cube, ball)];
    if edges == "all" {
        // Read from the body, not from the distances: every convex edge of the cube's faces,
        // which is the arcs again (each edge is taken once) and every piece of a cube edge
        // there is, a quarter turn each, however short. One whose bend is not proved makes the
        // blend not made (lab_bend_undecided), never a smaller pick.
        js.push(convex(cube));
    }
    let out = if blend == "round" { round(body, js, s) } else { chamfer(body, js, s) };

    // the radius on a cube face of the blend's edge line: above A, some of each cube edge is left
    let line = if blend == "round" {
        sqrt((R - s) * (R - s) - (A - s) * (A - s))
    } else {
        sqrt(R * R - A * A) - s
    };
    // the angle about the ball's centre, from a face's axis, of the blend's edge line on the
    // ball: past 45 degrees neighbours cross, past 54.7356 (a cube corner's) the ball is gone.
    // Above the touch it is the cube edge that has to be used up. In mm on the ball, or on the flat
    let foot = 0.0;
    if centred && caps == 6 {
        foot = if blend == "round" { acos((A - s) / (R - s)) } else { acos(A / R) + s / R };
    }
    let past = if left == 12 { A - line } else { R * (foot - 0.7853981633974483) };
    let ballleft = R * (0.9553166181245093 - foot);
    if centred && !touch && left == 12 && edges == "arcs" && line > A {
        expect(out, #{ check: "clean", faces: 38 });
    } else if centred && !touch && caps == 6 && edges == "arcs" && line > 0.05 && past > 0.01 {
        // the blends run into each other: each of the 6 flats has a whole rail with one vertex
        // and one seam, 12 sharp lines join the blends, and the ball keeps 8 triangles (24
        // arcs, 24 corners) or, its last piece used up, nothing (8 corners)
        if ballleft > 0.01 {
            expect(out, #{ check: "clean", faces: 20, edges: 48, vertices: 30 });
        } else if ballleft < -0.01 {
            expect(out, #{ check: "clean", faces: 12, edges: 24, vertices: 14 });
        } else {
            expect(out, #{ check: "clean" });
        }
    } else if centred && edges == "all" && blend == "round" && R > s + sqrt(3.0) * (A - s) + 0.00001 {
        // no ball patch left at the corners: the rounded cube
        expect(out, #{ check: "clean", faces: 26 });
    } else if centred && !touch && left == 0 && past < 0.0 {
        // whole rings that stay apart
        expect(out, #{ check: "clean", faces: 13, edges: 21 });
    } else {
        expect(out, #{ check: "clean" });
    }
    show(out);
}

sweep("grid", #{ R: [14.5, 15.0, 16.5], s: [0.5, 1.0, 1.5, 2.0], blend: ["round", "chamfer"] });

// Smaller balls, the arcs whole circles.
sweep("small", #{ R: [10.5, 11.0, 12.0, 13.0, 14.0], s: [0.25, 0.5, 1.0, 1.5], blend: ["none", "round", "chamfer"] });

// The ball moved along one, two and three axes.
sweep("offset", #{ R: [11.0, 13.0, 15.0], x: [0.0, 2.0, 6.0], y: [0.0, 3.0], z: [0.0, 4.0], blend: ["none", "round", "chamfer"] });

gate(#{ blend: "none" });
gate(#{ });
gate(#{ blend: "chamfer" });
gate(#{ R: 14.5 });
gate(#{ blend: "chamfer", s: 2.0 });
gate(#{ edges: "all" });
gate(#{ edges: "all", blend: "chamfer" });
gate(#{ blend: "none", R: 12.0 });
gate(#{ R: 12.0 });
gate(#{ blend: "none", x: 2.0, y: 3.0, z: 4.0 });
