// Written for solidcorex. Apache-2.0.
// A loft from a square whose sides are concave arcs to a circle, leaving at an angle at both
// ends, then rounded on its corner seams, its top rim and its base outline (Brett's design 34,
// 12-20; PF6126-PF6130).
//
// The design: section 1 on z = 0, the square with corners (+-10, +-10) whose four sides are
// circular arcs dipping `sag` in at their middles (2: radius 26, through (0, +-8) and (+-8, 0));
// the +y side may dip `sag_odd` instead (0 a straight side). Section 2 on z = 20: the circle
// r 5 on the axis. The loft leaves the square at a0 = 15 deg and reaches the circle at
// a1 = 30 deg, strength 1 (positive: turned out from the free loft's way). Then `side` rounds
// the four corner seams (the design's Fillet1, r 2; `loft_seams`), `top` the top rim and `bot`
// the base outline (Brett: "add filleting the top and the bottom as well"), in that order.
// The defaults are the loft alone (side 0): the design's seam rounds are refused under Prove
// (trace_rail, PF6126), and the viewer opens every case at its defaults; side 2 is the design.
//
//   split  on: the sketch's inner square touches each side at its middle, so each side is two
//          pieces with a smooth vertex between (the design's 5 regions merged); off: one piece
//          per side (Brett: the inner square as construction lines). The same loft on
//          scx, each half with a face of its own (issue 1497); not with `hold` points, nor on
//          solidcore: 8 walls against 4 (PF6127, sag 2: 5105.4 against 5278.1).
//   start, cw  which side the section's loop starts with (0 -y, 1 +x, 2 +y, 3 -x) and its sense
//          (cw: the pieces in reverse order, starting with the end of the side before `start`):
//          the same solid, another parameterisation of the loft (PF6126: some orders refuse the
//          seam rounds on scx).
//   limit_swell  on: the walls are kept near the free loft (scx only; PF6128, Brett 12-22: an
//          option); off, the default: they swell as far as the angles carry them. At sag 2
//          and 3 the limit asks nothing. From sag 3.5 scx refuses the loft either way
//          (loft_walls_cross): its walls hold the asked angle all along the bent sides, and so
//          built they cross at the corners. solidcore has no such option and builds the same
//          loft either way, its walls off the angle (at sag 4 its seams run out to 30.6 from a
//          section that reaches 10).
//   hold   all, the default: scx holds the angles at every point of both ends. points: at the
//          sections' control points only, the rule before PF8131, which a design saved then keeps
//          (Brett's D137; scx only: solidcore has this rule alone), and its sections are read as
//          they are drawn (without `LoftRules::whole_curves`).
//   leave  which ends take their angle: both, first (a0 only), last (a1 only), none.
//
// Truth: the loft has no closed form. With split off, at sag 2, it is 5177.184734411, the wall
// that holds the asked angles all along both ends, integrated apart from both kernels; scx
// builds it, solidcore 5278.116014 (docs/12 loft-leave-creases-circles). With split on it is the
// same (issue 1497). The four seam rounds are far apart and independent (one removes a quarter
// of what all four do).
// What a seam round takes has an integral with no kernel in it (PF6184): with both ends turned
// 30.285762960 a seam; with the base alone 33.517805773.
// The sag of a square's side is at most
// 10 (sqrt 2 - 1) = 4.1421: past it neighbouring arcs cross at their corner (refused by `arcs`);
// from about 4.13 a corner's leave runs along its sides (scx: loft_end_along_side).
// solidcore refuses the loft from 4.125.
//
// Counts (derived, gated on the loft and on the seam rounds alone): n pieces (4, or 8 split)
// make n walls and two caps, n + 2 faces; the base outline's n edges, the top circle cut into n
// by the match, and n seams, 3 n edges. A seam round adds its face, turns the seam into its two
// rails and adds its cross-section in the base outline; it runs out to a point on the top rim
// (the crease fades there), so nothing is added at the top: 4 rounds add 4 faces and 8 edges.

describe("concave_square_loft", "Loft from a square of concave arcs to a circle, leaving at an angle at both ends; corner-seam, top-rim and base-outline rounds");

let sag     = param("sag", 2.0, #{ min: 0.0, max: 4.14, unit: "mm" });
let sag_odd = param("sag_odd", -1.0, #{ min: -1.0, max: 4.1, unit: "mm" });   // -1: the same as sag
let split   = choice("split", "on", ["on", "off"]);
let start   = param("start", 0.0, #{ min: 0.0, max: 3.0 });
let cw      = choice("cw", "no", ["no", "yes"]);
let leave   = choice("leave", "both", ["both", "first", "last", "none"]);
let limit_swell = choice("limit_swell", "off", ["off", "on"]);
let hold    = choice("hold", "all", ["all", "points"]);
let a0      = param("a0", 15.0, #{ min: -85.0, max: 85.0, unit: "deg" });
let a1      = param("a1", 30.0, #{ min: -85.0, max: 85.0, unit: "deg" });
let side    = param("side", 0.0, #{ min: 0.0, max: 3.0, unit: "mm" });
let top     = param("top", 0.0, #{ min: 0.0, max: 2.0, unit: "mm" });
let bot     = param("bot", 0.0, #{ min: 0.0, max: 2.0, unit: "mm" });

const H = 10.0;     // the square's half-size
const Z = 20.0;     // section 2's height
const RC = 5.0;     // the circle's radius
let so = if sag_odd < 0.0 { sag } else { sag_odd };
let up = [0.0, 0.0, 1.0];

// the sides counter-clockwise from -y: -y, +x, +y (the odd one), -x
let sq = arcs([[-H, -H], [H, -H], [H, H], [-H, H]], [sag, sag, so, sag],
              #{ split: split == "on", start: start, cw: cw == "yes" });
let ends = if leave == "both" { [a0, a1] } else if leave == "first" { [a0, ()] }
           else if leave == "last" { [(), a1] } else { [(), ()] };
let body = loft(frame([0.0, 0.0, 0.0], up, [1.0, 0.0, 0.0]), sq,
                frame([0.0, 0.0, Z], up, [1.0, 0.0, 0.0]), disc([0.0, 0.0], RC),
                #{ leave: ends, strength: [1.0, 1.0], limit_swell: limit_swell == "on", hold: hold });
let n = if split == "on" { 8 } else { 4 };
expect(body, #{ check: "clean", faces: n + 2, edges: 3 * n });
show(body);

let out = body;
if side > 0.0 {
    out = round(out, loft_seams(out), side);
    if top == 0.0 && bot == 0.0 {
        expect(out, #{ check: "clean", faces: n + 6, edges: 3 * n + 8 });
    } else {
        expect(out, #{ check: "clean" });
    }
}
if top > 0.0 {
    out = round(out, in_plane(out, [0.0, 0.0, Z], up), top);
    expect(out, #{ check: "clean" });
}
if bot > 0.0 {
    out = round(out, in_plane(out, [0.0, 0.0, 0.0], up), bot);
    expect(out, #{ check: "clean" });
}
show(out);

sweep("sag", #{ sag: [0.5, 1.0, 2.0, 3.0, 4.0], split: ["on", "off"], side: [0.0, 2.0] });
sweep("odd", #{ sag_odd: [0.0, 4.0], split: ["on", "off"], side: [0.0, 2.0] });
sweep("leave", #{ leave: ["both", "first", "last", "none"], split: ["on", "off"], side: [0.0, 2.0] });
sweep("swell", #{ sag: [2.0, 3.5, 4.0, 4.1, 4.125], limit_swell: ["off", "on"], split: ["on", "off"] });
sweep("order", #{ start: [0.0, 1.0, 2.0, 3.0], cw: ["no", "yes"], split: ["off"] });
sweep("rims", #{ top: [0.0, 0.5, 1.0, 2.0], bot: [0.0, 0.5, 1.0, 2.0], side: [0.0, 2.0] });

gate(#{});                                            // the loft alone
gate(#{ side: 2.0 });                                 // Brett's design
gate(#{ split: "off" });                              // the unsplit loft
gate(#{ split: "off", side: 2.0 });                   // its seams rounded, loop from -y
gate(#{ split: "off", side: 2.0, start: 1.0 });       // the same from +x (PF6126)
gate(#{ top: 1.0, bot: 1.0 });                        // top and base rounds, no seams
gate(#{ side: 2.0, bot: 1.0 });                       // seams and base (PF6129)
gate(#{ sag: 4.0 });                                  // the near-cusp corners (PF6128)
gate(#{ sag: 4.0, split: "off", limit_swell: "on" });  // the same corners, the swell limited
gate(#{ sag: 4.125, split: "off", limit_swell: "on" });
