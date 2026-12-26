// Written for solidcorex. Apache-2.0.
// Two crossing ovals of one sketch, extruded to different heights with one taper and joined
// (PF7701 to PF7704, 12-23).
//
// Ellipse A about the origin, semi-axes 10 in x and 15 in y; ellipse B about (0, 7.5 - lower),
// semi-axes 20 in x and 7.5 in y. B is extruded `hb` up, A `ha` up, and A joined to B. As drawn
// (lower 0) they cross at (+-9.977753, 1) and touch at (0, 15); 1 mm lower they only cross, at
// four places.
//
// Related: tapered_stadium, also two regions of one sketch extruded to different heights with
// one taper and joined. Its outlines are circles and their tangent lines, which never cross, so
// its walls are planes and cones; here both walls are ovals that cross.
//
//   draft   the walls' lean, degrees, positive narrowing upward: 0, 5 or -5 (SolidCraft's taper
//           writes 5 as -5).
//   hb, ha  the heights of B and A: 20 and 10 as drawn, 20 and 20, 20 and 25.
//   lower   how far B stands below its drawn place: 0 or 1.
//   sketch  one: both ovals in one sketch, so each outline is cut where they cross and both
//           walls have a seam on that line; two: each oval drawn alone, cut at its axis ends only.
//   walls   each: every piece of an outline its own wall; one: untapered, the pieces of one
//           ellipse one wall, as SolidCraft joins them, its seam where the outline starts: on the
//           right-hand crossing for both ovals of one sketch (PF7702).
//   cap     1 mm lower only: whole: A is its whole ellipse; cut: A without the piece that
//           stands out above B's top, as the user's picks leave it out. Its outline then turns
//           onto B's at a real corner, where two oval walls meet (PF7703).
//   corner  how the taper closes a real corner of an outline, so cap = cut only: extend, each
//           wall runs on as itself, which neither kernel does for an oval's wall (both refuse);
//           tangent, the rule SolidCraft falls back on there (PF7703). Leaning in, the walls are
//           then ruled from the outline to its offset at the top, cut where the offsets cross, so
//           they stand up to 0.00075 mm off the constant lean, and their straight seam 0.00135.
//   show    both (the join), or a or b: that oval on its own.
//
// Expected of each oval alone: every seam between two pieces of its wall lies inside one smooth
// surface (one drawn curve, one lean), so it is proved G2, and both rims are creases (`seams`).
//
// The volume: the integral over the height z of the area of the two outlines' union, each
// outline moved in by z tan(draft): 2 int max(wA, wB) dy over y, wA and wB the moved ovals'
// half widths (tests/two_ovals.rs). At draft 0 it is 150 pi hb + k ha, k the area of A outside
// B, where ha <= hb.

describe("two_ovals", "Two crossing ovals of one sketch, tapered and joined: smooth seams, walls that cross on their own seams");

let draft  = param("draft", 5.0, #{ min: -5.0, max: 5.0, unit: "deg" });
let hb     = param("hb", 20.0, #{ min: 5.0, max: 30.0, unit: "mm" });
let ha     = param("ha", 10.0, #{ min: 5.0, max: 30.0, unit: "mm" });
let lower  = param("lower", 0.0, #{ min: 0.0, max: 1.0, unit: "mm" });
let sketch = choice("sketch", "one", ["one", "two"]);
let walls  = choice("walls", "each", ["each", "one"]);
let cap    = choice("cap", "whole", ["whole", "cut"]);
let corner = choice("corner", "extend", ["extend", "tangent"]);
let shown  = choice("show", "both", ["both", "a", "b"]);

let c = 7.5 - lower;

// where they cross: x^2 from A put into B, a quadratic in y
let qa = 1.0 / 56.25 - 1.0 / 900.0;
let qb = -c / 56.25;
let qc = c * c / 56.25 - 0.75;
let root = sqrt(qb * qb - qa * qc);
let cuts_a = [];
let cuts_b = [];
if sketch == "one" {
    for y in [(-qb - root) / qa, (-qb + root) / qa] {
        // the touch at A's top is an axis end of both already
        if y < 15.0 - 0.000001 {
            let x = 10.0 * sqrt((1.0 - y / 15.0) * (1.0 + y / 15.0));
            for side in [1.0, -1.0] {
                cuts_a.push(atan2(y / 15.0, side * x / 10.0) * 180.0 / pi());
                cuts_b.push(atan2((y - c) / 7.5, side * x / 20.0) * 180.0 / pi());
            }
        }
    }
}

let a = ();
let b = ();
if cap == "cut" && (sketch == "two" || lower <= 0.0) {
    throw "cap = cut needs the ovals 1 mm apart in one sketch: as drawn nothing of A stands out above B";
}
if corner == "tangent" && (cap != "cut" || draft == 0.0) {
    throw "corner = tangent needs cap = cut and a taper: nothing else here has a corner to close";
}
let one = walls == "one";
// just under the drawn place the upper crossings are still taken for the touch at A's top
if cap == "cut" && cuts_a.len() < 4 {
    throw "cap = cut needs the ovals to cross at four places: lower is too small for that";
}
if one && (draft != 0.0 || cap == "cut") {
    throw "walls = one needs draft 0 and whole ovals: a tapered piece is its own wall";
}
// A's outline: the whole ellipse, or it from the upper crossing on the left round the bottom to
// the one on the right, closed over B's top
let oval_a = if cap == "whole" {
    ellipse([0.0, 0.0], [10.0, 15.0], cuts_a, one)
} else {
    let c0 = [0.0, 0.0];
    let ra = [10.0, 15.0];
    ellipse_arcs([
        [c0, ra, cuts_a[3] - 360.0, cuts_a[1] - 360.0],
        [c0, ra, cuts_a[1] - 360.0, cuts_a[0]],
        [c0, ra, cuts_a[0], cuts_a[2]],
        [[0.0, c], [20.0, 7.5], cuts_b[2], cuts_b[3]],
    ])
};
let base = frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
if shown != "a" {
    b = tapered(base, ellipse([0.0, c], [20.0, 7.5], cuts_b, one), hb, draft);
    expect(b, #{ check: "clean", seams: if one { 1 } else { 4 + cuts_b.len() } });
    show(b);
}
if shown != "b" {
    a = tapered(base, oval_a, ha, draft, corner);
    // cut, the outline has A's bottom and sides cut at the axis ends and the lower crossings
    // (three axis ends, two crossings) and B's top cut at its axis end: six seams, two corners
    let seams_a = if one {
        1
    } else if cap == "whole" { 4 + cuts_a.len() } else { 6 };
    if one && lower > 0.0 && sketch == "one" {
        // the lower crossings stand 0.005 mm above A's axis ends: scx cuts the one wall at so
        // short a piece, the pin does not
        expect(a, #{ check: "clean" });
    } else if corner == "tangent" {
        // no count: beside a wall ruled to its cut, and where a wall runs on as its tangent
        // plane, the walls share a tangent plane along the seam but not their curvature
        expect(a, #{ check: "clean" });
    } else {
        expect(a, #{ check: "clean", seams: seams_a });
    }
    show(a);
}
if shown == "both" {
    let body = union(b, a);
    expect(body, #{ check: "clean" });
    show(body);
}

sweep("grid", #{
    draft: [-5.0, 0.0, 5.0],
    ha: [10.0, 20.0, 25.0],
    lower: [0.0, 1.0],
    sketch: ["one", "two"],
});

sweep("one_wall", #{
    draft: [0.0],
    ha: [10.0, 20.0, 25.0],
    lower: [0.0, 1.0],
    sketch: ["one", "two"],
    walls: ["one"],
});

gate(#{});
gate(#{ show: "a" });
gate(#{ draft: 0.0 });
gate(#{ draft: 0.0, walls: "one" });
gate(#{ lower: 1.0, cap: "cut" });
gate(#{ lower: 1.0, cap: "cut", corner: "tangent" });
