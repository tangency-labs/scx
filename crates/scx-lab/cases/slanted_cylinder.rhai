// Written for solidcorex. Apache-2.0.
// Row PF6829: a cylinder (radius 10, 40 high) with everything above the slanted plane z = h - t y
// removed, and the edge the cut leaves on the wall rounded or chamfered. Part of the case
// slanted_cut (the same cut on a cone) until row PF10852.
//
// Where the plane passes above the base's rim its edge on the wall is a whole ellipse (h 12). Where
// it also crosses the base (h under 10 t) that edge is an arc of one, and the cut meets the base in a
// second, straight edge. Where it passes through the flat top (h over 40 - 10 t) part of the flat is
// left standing: the flat is a face of the post, so "both" and "wall" pick the crease between flat and
// cut with the wall's edge, and only the flat's own rim stays sharp. `edges` picks the wall's edge and
// the straight one, either alone, or the wall's edge alone under a flat ("rim": the flat is then the
// face of a lid cut off a taller post).
//
// Truth: each round takes the material past its ball, an integral over the normal planes of the
// ball's centre curve (the wall's edge: the ellipse where wall and plane, moved in by r, meet).

describe("slanted_cylinder", "A cylinder cut by a slanted plane, clear of its base, across it or through its flat top; the edges the cut leaves rounded or chamfered");

let h     = param("h", 12.0, #{ min: 1.0, max: 45.0, unit: "mm" });   // the plane's height on the axis
let t     = param("t", 0.3, #{ min: 0.0, max: 1.0 });                 // its fall along +y
let r     = param("r", 0.5, #{ min: 0.05, max: 12.0, unit: "mm" });
let seam  = param("seam", 0.0, #{ min: 0.0, max: 360.0, unit: "deg" });
let edges = choice("edges", "both", ["both", "wall", "base", "rim"]);
let blend = choice("blend", "round", ["none", "round", "chamfer"]);

let up = [0.0, 0.0, 1.0];
// the post starts 5 below and is cut off at z = 0 by its own box, so the base is not a face of the
// post: the wall's edge and the straight one are each picked alone
let low = frame([0.0, 0.0, -5.0], up, [cos_deg(seam), sin_deg(seam), 0.0]);
let more = if edges == "rim" { 10.0 } else { 0.0 };
let post = cylinder(low, 10.0, 45.0 + more);
let below = box(frame([-40.0, -40.0, -10.0], up), 80.0, 80.0, 10.0);
let above = box(frame([-40.0, -40.0, h + 40.0 * t], [0.0, t, 1.0], [1.0, 0.0, 0.0]), 80.0, 100.0, 60.0);
let cut = subtract(subtract(post, below), above);
let lid = box(frame([-40.0, -40.0, 40.0], up), 80.0, 80.0, 40.0);
let body = if edges == "rim" { subtract(cut, lid) } else { cut };
expect(body, #{ check: "clean" });
show(body);

if blend != "none" {
    let edge = switch edges {
        "wall" | "rim" => [between(post, above)],
        "base" => [between(below, above)],
        _ => if h < t * 10.0 { [between(post, above), between(below, above)] } else { [between(post, above)] },
    };
    let out = if blend == "round" { round(body, edge, r) } else { chamfer(body, edge, r) };
    expect(out, #{ check: "clean" });
    show(out);
}

sweep("size", #{ h: [2.0, 3.0, 12.0], r: [0.1, 0.25, 0.5, 1.0, 2.0, 3.0], blend: ["round", "chamfer"] });

gate(#{});
// row PF7317: the wall seam at the end of the crease
gate(#{ h: 40.0, r: 2.27 });
gate(#{ h: 40.0, r: 3.0 });
