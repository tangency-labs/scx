// Written for solidcorex. Apache-2.0.
// Row PF6829: a cone (radius 20 at z = 0, narrowing upward by `angle` degrees, 25 high) or a
// cylinder (radius 10, 40 high) with everything above the slanted plane z = h - t y removed, and
// the edge the cut leaves on the wall rounded or chamfered.
//
// Two shapes by h and t. Where the plane passes above the base's rim its edge on the wall is a
// whole ellipse (h 12). Where it also crosses the base (h 3, t 0.3: along y = 10) that edge is
// an arc of one, and the cut meets the base in a second, straight edge 34.6 long between the
// arc's ends, a sharp one: 16.7 degrees inside the material. `edges` picks both (one closed
// selection with two corners), the wall's alone or the straight one alone.
//
// Truth: each round takes the material past its ball, an integral over the normal planes of the
// ball's centre curve (the wall's edge: the ellipse where wall and plane, moved in by r, meet; the
// straight one: a line), and at the corners the two are joined, not added. For the cone at h 3,
// t 0.3: body 3557.263437 mm3; both edges rounded 0.5 3505.8338, 1.0 3345.5949. The base is used
// up where the ball touches base, cut and wall at once: r = 30 / (cot 8.35 deg + cot 35 deg) = 3.640.

// High up (h 21.8 and more at t 0.3) the plane leaves part of the flat top standing. The flat is a
// face of the post, so "both" and "wall" pick the crease between flat and cut with the wall's
// edge; only the flat's own rim stays sharp. "rim" picks the wall's edge alone there: the flat is
// then the face of a lid cut off a taller post. Past round 3.324 or chamfer 1.668 (h 25, t 0.3) the
// band's foot on the wall lies below the flat all the way round and its sharp rim is gone (row
// PF7156): the body is the whole ellipse's band cut by the flat's plane, less the crease's own band.
// Volumes by the same integral. The cut's face is used up at chamfer 6.388.

describe("slanted_cut", "A cone or cylinder cut by a slanted plane, clear of its base or across it; the edges the cut leaves rounded or chamfered");

let kind  = choice("kind", "cone", ["cone", "cylinder"]);
let h     = param("h", 12.0, #{ min: 1.0, max: 45.0, unit: "mm" });   // the plane's height on the axis
let t     = param("t", 0.3, #{ min: 0.0, max: 1.0 });                 // its fall along +y
let r     = param("r", 0.5, #{ min: 0.05, max: 12.0, unit: "mm" });
let angle = param("angle", 20.0, #{ min: 5.0, max: 35.0, unit: "deg" });
let seam  = param("seam", 0.0, #{ min: 0.0, max: 360.0, unit: "deg" });
let edges = choice("edges", "both", ["both", "wall", "base", "rim"]);
let blend = choice("blend", "round", ["none", "round", "chamfer"]);

let up = [0.0, 0.0, 1.0];
// the post starts 5 below and is cut off at z = 0 by its own box, so the base is not a face of the
// post: the wall's edge and the straight one are each picked alone
let low = frame([0.0, 0.0, -5.0], up, [cos_deg(seam), sin_deg(seam), 0.0]);
let more = if edges == "rim" { 10.0 } else { 0.0 };
let post = if kind == "cone" { tapered(low, disc([0.0, 0.0], 20.0 + 5.0 * tan(angle * pi() / 180.0)), 30.0 + more, angle) } else { cylinder(low, 10.0, 45.0 + more) };
let below = box(frame([-40.0, -40.0, -10.0], up), 80.0, 80.0, 10.0);
let above = box(frame([-40.0, -40.0, h + 40.0 * t], [0.0, t, 1.0], [1.0, 0.0, 0.0]), 80.0, 100.0, 60.0);
let cut = subtract(subtract(post, below), above);
let lid = box(frame([-40.0, -40.0, if kind == "cone" { 25.0 } else { 40.0 }], up), 80.0, 80.0, 40.0);
let body = if edges == "rim" { subtract(cut, lid) } else { cut };
expect(body, #{ check: "clean" });
show(body);

if blend != "none" {
    let edge = switch edges {
        "wall" | "rim" => [between(post, above)],
        "base" => [between(below, above)],
        _ => if h < t * (if kind == "cone" { 20.0 } else { 10.0 }) { [between(post, above), between(below, above)] } else { [between(post, above)] },
    };
    let out = if blend == "round" { round(body, edge, r) } else { chamfer(body, edge, r) };
    expect(out, #{ check: "clean" });
    show(out);
}

sweep("size", #{ kind: ["cone", "cylinder"], h: [3.0, 12.0], r: [0.1, 0.25, 0.5, 1.0, 2.0, 3.0], blend: ["round", "chamfer"] });
sweep("seam", #{ h: [3.0], seam: steps(0.0, 345.0, 24), r: [0.5, 1.0] });
sweep("slope", #{ h: [3.0, 6.0, 12.0], t: [0.1, 0.3, 0.5, 0.8], r: [0.5, 1.0] });

gate(#{});
gate(#{ h: 3.0 });
gate(#{ h: 3.0, r: 1.0 });
gate(#{ h: 3.0, blend: "chamfer" });
gate(#{ kind: "cylinder" });
sweep("flat", #{ h: [22.0, 23.0, 25.0, 27.0], edges: ["both", "rim"], blend: ["round", "chamfer"], r: [1.0, 2.0, 4.5] });
// row PF7156: the lab report's setting and its neighbours, either side of the rim's end
gate(#{ h: 25.0, blend: "chamfer", r: 1.6 });
gate(#{ h: 25.0, blend: "chamfer", r: 2.0 });
gate(#{ h: 25.0, blend: "chamfer", r: 4.5 });
gate(#{ h: 25.0, blend: "chamfer", r: 4.5, seam: 181.0 });
gate(#{ h: 25.0, r: 3.5 });
gate(#{ h: 25.0, r: 8.0 });
gate(#{ h: 22.0, r: 2.0 });
gate(#{ h: 25.0, r: 4.5, edges: "rim" });
// row PF7317: the wall seam at the end of the crease
gate(#{ kind: "cylinder", h: 40.0, r: 2.27 });
gate(#{ kind: "cylinder", h: 40.0, r: 3.0 });
// row PF7321: the wall seam beside the crossing of the two bands
gate(#{ h: 23.0, r: 2.0, seam: 225.0 });
// row PF7255: the two bands cross on the cut's face, on the border of both
gate(#{ h: 22.0, r: 0.95 });
gate(#{ h: 22.0, r: 1.0 });
gate(#{ h: 22.0, r: 1.05 });
gate(#{ h: 23.0, r: 2.3 });
gate(#{ h: 23.0, r: 3.0 });
gate(#{ h: 23.0, r: 4.0 });
gate(#{ h: 24.0, t: 0.1, r: 1.0 });
