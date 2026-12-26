// Written for solidcorex. Apache-2.0.
// A hinge lug with an inclined end. Extrusion along +Z, all lengths in mm.
// On the blank pick the three planar faces at z = length/2:
// A (-a, c/2), middle (0, height), B (a, c/2). No radius input.
// The centre (0,c) is a from each wall and from y = height + slope*x.
// Contacts are (-a,c), (-a*slope/sec,c+a/sec), (a,c). The roof disappears.
//
// "section" is an independent target. "edge_pair" is a comparison using
// two ordinary edge rounds, not a three-face operation. Drill afterwards:
// a closed pin hole breaks out through the crown, then clears it entirely.

describe("tri_tangent_lug", "Inclined hinge lug: three tangent supports, an independent crown and an eccentric pin hole");

let width = param("width", 28.0, #{ min: 20.0, max: 36.0, unit: "mm" });
let tilt = param("tilt", 17.0, #{ min: -28.0, max: 28.0, unit: "deg" });
let length = param("length", 42.0, #{ min: 38.0, max: 70.0, unit: "mm" });
let bore = param("bore_radius", 2.0, #{ min: 1.0, max: 2.5, unit: "mm" });
let offset = param("offset", 0.78, #{ min: 0.0, max: 1.35, unit: "half widths" });
let route = choice("route", "section", ["blank", "section", "edge_pair"]);
let drill = choice("drill", "on", ["off", "on"]);

let height = 38.0;
let a = width / 2.0;
let slope = sin_deg(tilt) / cos_deg(tilt);
let sec = hypot(1.0, slope);
let c = height - a * sec;
let up = [0.0, 0.0, 1.0];
let axis = [1.0, 0.0, 0.0];
let base = frame([0.0, 0.0, 0.0], up, axis);
let left = height - a * slope;
let right = height + a * slope;
let blank = extruded(base, polygon([[-a, 0.0], [a, 0.0], [a, right], [-a, left]]), length);
expect(blank, #{ check: "clean", solids: 1, faces: 6, volume: [width * height * length, 0.001] });
show(blank);

if route != "blank" {
    let head = if route == "section" {
        let rim = arc_polygon([[-a, c], [-a, 0.0], [a, 0.0], [a, c]], [0.0, c + a]);
        extruded(base, rim, length)
    } else {
        let mid = length / 2.0;
        round(blank, edges_at([[-a, left, mid], [a, right, mid]]), a)
    };
    // Two corner losses sum to a^2 (2 sec(tilt) - pi/2) per mm.
    let area = width * height - a * a * (2.0 * sec - pi() / 2.0);
    expect(head, #{ check: "clean", solids: 1, volume: [area * length, 0.001] });
    show(head);

    if drill == "on" {
        let x = a * offset;
        let y = a / 2.0;
        let d = hypot(x, y);
        // The entire bit lies above the spring line. Its overlap with the
        // crown is the common lens of two discs. Zero inner web is singular.
        let cut_area = if d <= a - bore {
            pi() * bore * bore
        } else if d >= a + bore {
            0.0
        } else {
            let u = (d * d + a * a - bore * bore) / (2.0 * d);
            let v = d - u;
            let h = sqrt((a + bore - d) * (a + bore + d) * (d - a + bore) * (d + a - bore)) / (2.0 * d);
            a * a * atan2(h, u) + bore * bore * atan2(h, v) - d * h
        };
        let bit = cylinder(frame([x, c + y, -1.0], up, axis), bore, length + 2.0);
        let done = subtract(head, bit);
        // At exact inner contact inspect the zero-thickness line.
        if d != a - bore {
            expect(done, #{ check: "clean", solids: 1, volume: [(area - cut_area) * length, 0.001] });
        }
        show(done);
    }
}

sweep("roof", #{ tilt: [-24.0, 0.0, 24.0], route: ["section", "edge_pair"], drill: ["off"] });
sweep("breakout", #{ offset: [0.5, 0.78, 1.18], route: ["section"], drill: ["on"] });
gate(#{ route: "blank", drill: "off" });
gate(#{ route: "section", drill: "off" });
gate(#{ route: "edge_pair", tilt: 0.0, drill: "off" });
gate(#{ offset: 0.5 });
gate(#{});
gate(#{ offset: 1.18 });
