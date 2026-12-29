// Written for solidcorex. Apache-2.0.
// A user's design (53, 2026-12-26) from its plain values (PF9589): a disc of radius 18 with a
// pointed tip at (6, 25), z -10 to 10; everything in front of y = 0 above z = 0 cut away and, behind it,
// a groove: a floor arc of radius 5 that starts flat at y = 0 and turns up by `ramp` degrees into a flat ramp to
// the top. On the cleared half stands a half disc 10 high, its walls leaning in by `lean`, its flat
// side along the groove. Seven edges are rounded `r` in one blend: the two ends of the groove's floor
// and of its ramp, the foot of the half disc's flat side, and that side's two upright edges. Below a
// ramp of 56.8 degrees the ramp's end on the disc's side runs on past the disc onto the tip's flat (at y 9.25)
// and is two edges there, eight in all (PF11511); the flat side's end is one edge at every ramp.
//
// What the sliders change. At (18, 0, 0) and (-18, 0, 0) four edges meet: the foot (inward), the half
// disc's upright (outward), the groove's end (outward) and the crease where the half disc's leaning
// wall stands on the disc's straight one, which `lean` 0 takes away. `edges` picks what is
// rounded there: `ends_disc` or `ends_flat` the groove's whole end on the round side or on the tip's flat,
// `foot`, `uprights`, `corner` the three at (18, 0, 0), or `all` of them. In the last two, edges that bend
// inward and outward meet.
// `r` ends at 3: the groove's floor turns with a radius of 5, and the half disc is 10 high.

describe("ramped_groove_disc", "A pointed disc with a ramped groove and a tapered half disc beside it; the groove's ends, the half disc's foot and its upright edges rounded together");

let r     = param("r", 2.0, #{ min: 0.0, max: 3.0, unit: "mm" });
let edges = choice("edges", "ends_disc", ["ends_disc", "ends_flat", "foot", "uprights", "corner", "all"]);
let ramp  = param("ramp", 60.0, #{ min: 30.0, max: 80.0, unit: "deg" });
let lean  = param("lean", 5.0, #{ min: 0.0, max: 10.0, unit: "deg" });

let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];
let d = 18.0;
// the tip's line touches the disc where the angle from the tip's bearing is acos(18 / |tip|)
let far = hypot(6.0, 25.0);
let at = atan2(25.0, 6.0) - acos(d / far);
let tangent = [d * cos(at), d * sin(at)];
let base = extruded(frame([0.0, 0.0, -10.0], up, x), arc_polygon([tangent, [6.0, 25.0], [-d, 0.0]], [0.0, -d]), 20.0);
// the groove in the y, z plane (its frame's x is y and its y is z), pulled along x
let c = cos_deg(ramp);
let s = sin_deg(ramp);
let low = [5.0 * s, 5.0 * (1.0 - c)];
let end = low[0] + (10.0 - low[1]) * c / s;
let half = ramp / 2.0;
// past the top by 5 and past the front, so that no face of the cut lies in a face of the disc
let groove = extruded(frame([-40.0, 0.0, 0.0], x, [0.0, 1.0, 0.0]),
    arc_polygon([low, [end + 5.0 * c / s, 15.0], [-30.0, 15.0], [-30.0, 0.0], [0.0, 0.0]],
                [5.0 * sin_deg(half), 5.0 * (1.0 - cos_deg(half))]), 80.0);
let rest = tapered(frame([0.0, 0.0, 0.0], up, x), arc_polygon([[d, 0.0], [-d, 0.0]], [0.0, -d]), 10.0, lean);
let body = union(subtract(base, groove), rest);
expect(body, #{ check: "clean" });
show(body);
if r > 0.0 {
    // the ends of the floor and of the ramp at the middle of each, on the tip's flat at -x and the disc at +x
    let flat = |y| -18.0 + 24.0 / 25.0 * y;
    let round_x = |y| sqrt(d * d - y * y);
    let floor = [5.0 * sin_deg(half), 5.0 * (1.0 - cos_deg(half))];
    let on_ramp = [(low[0] + end) / 2.0, (low[1] + 10.0) / 2.0];
    let in_by = 5.0 * sin_deg(lean) / cos_deg(lean);
    let picks = [];
    if edges == "ends_disc" || edges == "all" {
        picks.push([round_x.call(floor[0]), floor[0], floor[1]]);
        // the ramp's edge on the disc runs to the top, or to the seam with the tip's flat where that comes first
        let top = if end < tangent[1] { end } else { tangent[1] };
        let h = |y| low[1] + (y - low[0]) * s / c;
        if low[0] < tangent[1] { let y = (low[0] + top) / 2.0; picks.push([round_x.call(y), y, h.call(y)]); }
        if end > tangent[1] {
            let y = ((if low[0] > tangent[1] { low[0] } else { tangent[1] }) + end) / 2.0;
            let t = (y - tangent[1]) / (25.0 - tangent[1]);
            picks.push([tangent[0] + t * (6.0 - tangent[0]), y, h.call(y)]);
        }
    }
    if edges == "ends_flat" || edges == "all" {
        for p in [floor, on_ramp] { picks.push([flat.call(p[0]), p[0], p[1]]); }
    }
    if edges == "foot" || edges == "all" { picks.push([0.0, 0.0, 0.0]); }
    if edges == "uprights" || edges == "all" {
        let w = sqrt((d - in_by) * (d - in_by) - in_by * in_by);
        picks += [[w, -in_by, 5.0], [-w, -in_by, 5.0]];
    }
    if edges == "corner" {
        let w = sqrt((d - in_by) * (d - in_by) - in_by * in_by);
        picks = [[round_x.call(floor[0]), floor[0], floor[1]], [0.0, 0.0, 0.0], [w, -in_by, 5.0]];
    }
    let out = round(body, edges_at(picks), r);
    expect(out, #{ check: "clean" });
    show(out);
}
gate(#{});
