// Written for solidcorex. Apache-2.0.
// A loft through three circles about one axis: radius 20, a waist, and 20 again, the waist close to the
// first (docs/17-loft-decisions.md, 12-31). How far apart the sections count along the loft decides how
// the wall curves between them.
//
//   rules  new, the default: the sections are spaced by points on their curves, as in solidcore. The
//          waist is as wide as drawn. saved: by their control points, as scx made lofts before, and as
//          a loft saved then is made again. With the waist of 12 at 16 the neck is then 0.52 wide where
//          24 is drawn. solidcore has the first rule alone.
//   drawn  how each circle is drawn: whole, or in three arcs. By the new rule the spacing is the same.
//
// Truth: at waist 10, at 5 and top 40 the new wall is a parabola in radius and height turned about the
// axis, 16624.367010 by hand. The default is made again from section to section, 116156.349176 in
// solidcore.
//
// Counts: a wall for each arc, or one for a whole circle, and two caps; each wall has a seam up the loft
// and an edge at either end.

describe("narrow_neck_loft", "Loft through three circles with a waist near one end, by a new loft's rules or a saved one's");

let waist = param("waist", 12.0, #{ min: 2.0, max: 30.0, unit: "mm" });
let at    = param("at", 16.0, #{ min: 1.0, max: 35.0, unit: "mm" });
let top   = param("top", 160.0, #{ min: 40.0, max: 200.0, unit: "mm" });
let rules = choice("rules", "new", ["new", "saved"]);
let drawn = choice("drawn", "whole", ["whole", "thirds"]);

let level = |z| frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
let ring = |r| {
    if drawn == "whole" { return disc([0.0, 0.0], r); }
    let c = r / 2.0;
    let s = r * sqrt(3.0) / 2.0;
    // three arcs, each a third of a turn: it bulges by half the radius from its chord
    arcs([[r, 0.0], [-c, s], [-c, -s]], [-c, -c, -c])
};
let out = loft(level.call(0.0), ring.call(20.0), level.call(top), ring.call(20.0),
               #{ through: [[level.call(at), ring.call(waist)]], rules: rules });
let n = if drawn == "whole" { 1 } else { 3 };
expect(out, #{ check: "clean", faces: n + 2, edges: 3 * n });
show(out);

sweep("waist", #{ waist: [6.0, 10.0, 12.0, 16.0], at: [5.0, 8.0, 16.0], rules: ["new", "saved"], drawn: ["whole", "thirds"] });

gate(#{});
gate(#{ waist: 10.0, at: 5.0, top: 40.0 });
gate(#{ waist: 10.0, at: 5.0, top: 40.0, drawn: "thirds" });
