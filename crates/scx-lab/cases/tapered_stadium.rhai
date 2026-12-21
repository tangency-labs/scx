// Written for solidcorex. Apache-2.0.
// A tapered stadium with a tapered round boss at each end (PF5979, Brett's pick T, 12-20).
//
// The design: two circles of radius 10 at 30 mm centres joined by their tangent lines. The
// stadium (the sketch's middle region and both discs, merged) is extruded 10 high, and each
// disc `10 + rise` high, all with the same inward draft (SolidCraft's taper -5 deg); the
// bosses are joined to the stadium. Each boss is a frustum on the stadium's end circle with
// the stadium's draft, so the stadium's flat side walls are tangent to both cones along a
// line, and its round ends lie on the cones.
//
// Expected (Brett): no sliver face. Each flat side wall is one plane meeting the cone flanks
// tangentially, the stadium's top meets each cone in one arc. With no blend the body has
//   rise 0:  bottom, top, two side walls, two cone ends: 6 faces;
//   rise>0:  bottom, top, two side walls, two cones, two cone tops: 8 faces;
// that is the gate below (`expect faces`), so the lab flags any sliver or split.
// construction = pieces (PF6094) is another solid, 12 faces at every rise (draft > 0): at
// height z the waist's arc walls are at R + z t from the circles' centres while the bosses'
// cones are at R - z t, so a V groove (opening twice the draft) runs round each boss's inner
// half from the bottom arc up, and the waist's side walls (x from 2 sqrt(R z t)) reach a cone
// only at the bottom tangent point. The waist and the two bosses touch only along the two
// bottom arcs: no other face of one meets a face of another, so each keeps its own faces: the
// waist its bottom, top, two side walls and two arc walls (6), each boss its bottom, cone and
// cap (3). The bottoms share a plane but meet only along those arcs, walls rising on both
// sides, so they stay apart; at rise 0 each disc's top (radius R - H t) still misses the
// waist's top (from R + H t). With discs = halves and the bosses from the base (cones
// through, or rise 0) nothing covers either half of a boss's cone (the groove keeps the
// waist off it), so each cone stays two faces up its whole height: 14. With cones above the
// halves are only the frustums on the top, and the pieces' own discs below them are whole:
// both halves continue that whole cone across the top circle and join it, 12. Undrafted the
// groove closes: the merged solid and its count.
//
//   rise    how far the bosses continue past the stadium's top: 0 flush (the reduced repro),
//           10 the design's value, larger.
//   offset  the right-hand line's start off the exact tangent point of circle a, along the
//           line, the point snapped on the circle (the design has 7.46e-5): 0 / 1e-6 / 1e-5 /
//           7.46e-5 / 1e-3 (scx refused some of these before PF5937).
//   cones   `through`: the bosses extruded from the base, as in the design, and the stadium
//           joined to them; `above`: the bosses' frustums from the stadium's top up only (the
//           same solid).
//   construction  `merged`: the stadium is one profile (the sketch's middle region and both
//           discs merged before the taper), what SolidCraft's Extrude2 builds; `pieces`
//           (PF5990): the three profiles Extrude2 names each tapered on its own and joined:
//           the waist (the middle region, bounded by both circles from outside, so its arc
//           walls lean away from the cones) and both discs 10 high.
//   fillet1 none / on: the design's Fillet1, r 3 on the right-hand (y = -R) side wall's top
//           edge (`meeting` the wall's plane and the top's), on the unblended body.
//   side    the long side wall(s) Fillet1 rounds: `right` (y = -R, the design's), `left`
//           (y = +R, its mirror) or `both` (PF6036: Brett saw the end patch on either side).
//   split   none / cones: each boss's cone cut in two along its generators at +-90 deg from the
//           top's level up (`imprint` of a block over the middle), the input SolidCraft's
//           Fillet1 meets: its join keeps the cone's Extrude1 piece (the inner half above the
//           top) apart from the rest, so the fillet's end vertex has a smooth split edge
//           running up the cone (PF5990). The same solid, 10 faces (both kernels' imprints
//           also cut each piece at the cone's seam, and the pin each cap: scx 12, pin 14).
//   discs   whole / halves: each boss's disc one whole circle (its seam at angle 0, the cone
//           one face) or, as SolidCraft sweeps it, two arcs broken where the stadium's lines
//           meet the circle (-90 and 90 deg; circle a's -90 at the right-hand line's start, so
//           off by `offset`), so each boss's cone is two half-cone faces. The
//           union keeps the inner half's piece above the stadium's top apart from the rest:
//           the input SolidCraft's Fillet1 meets (PF6036).
//   blend   none / round / chamfer of the stadium top's outline (`in_plane`): the side
//           walls' top edges and the arcs where the top meets the bosses, round each boss and
//           back out; `size` the radius or distance. (Chosen by plane: by origin (`between`)
//           the merged boss/end-wall cone carries both shapes, so the smooth side-wall/cone
//           edges would be taken too.)
//
// Closed forms (no blend, offset 0; t = tan(draft), R = 10, L = 30, h = 10):
//   stadium  V = pi h/3 (R^2 + R r + r^2) + 2 L h (R + r)/2,  r = R - h t
//   boss     V = pi rise/3 (r^2 + r s + s^2),                 s = r - rise t
// The union is the stadium and the two boss parts above its top.

describe("tapered_stadium", "Tapered stadium with tapered round bosses rising past it; side walls tangent to the cones (no sliver), tangent offset, top-to-boss blend");

let rise   = param("rise", 10.0, #{ min: 0.0, max: 30.0, unit: "mm" });
let offset = param("offset", 0.0, #{ min: 0.0, max: 0.001, unit: "mm" });
let draft  = param("draft", 5.0, #{ min: 0.0, max: 15.0, unit: "deg" });
let cones  = choice("cones", "through", ["through", "above"]);
let blend  = choice("blend", "none", ["none", "round", "chamfer"]);
let size   = param("size", 1.0, #{ min: 0.1, max: 3.0, unit: "mm" });
let construction = choice("construction", "merged", ["merged", "pieces"]);
let fillet1 = choice("fillet1", "none", ["none", "on"]);
let split = choice("split", "none", ["none", "cones"]);
let side = choice("side", "right", ["right", "left", "both"]);
let discs = choice("discs", "whole", ["whole", "halves"]);

const R = 10.0;
const L = 30.0;
const H = 10.0;

if cones == "above" && rise <= 0.0 {
    throw "cones = above needs rise > 0";
}
if fillet1 == "on" && blend != "none" {
    throw "fillet1 and blend are separate designs: set one";
}

let up = [0.0, 0.0, 1.0];
let base = frame([0.0, 0.0, 0.0], up, [1.0, 0.0, 0.0]);
let stadium = if construction == "merged" {
    tapered(base, stadium([0.0, 0.0], [L, 0.0], R, offset), H, draft)
} else {
    let w = tapered(base, waist([0.0, 0.0], [L, 0.0], R, offset), H, draft);
    let a = tapered(base, disc([0.0, 0.0], R), H, draft);
    let b = tapered(base, disc([L, 0.0], R), H, draft);
    union(union(w, a), b)
};

// circle a's break: the right-hand line's start, `offset` along the line off the tangent point
let a_at = -90.0 + asin(offset / R) * 180.0 / pi();
// the right-hand line's unit direction, from its start P to (L, -R)
let ux = L - offset;
let uy = -R + sqrt((R - offset) * (R + offset));
let ul = hypot(ux, uy);
let ux = ux / ul;
let uy = uy / ul;
let disc_a = if discs == "whole" { disc([0.0, 0.0], R) } else { disc([0.0, 0.0], R, [a_at, 90.0]) };
let disc_b = if discs == "whole" { disc([L, 0.0], R) } else { disc([L, 0.0], R, [-90.0, 90.0]) };
let body = if rise == 0.0 || cones == "through" {
    let a = tapered(base, disc_a, H + rise, draft);
    let b = tapered(base, disc_b, H + rise, draft);
    union(union(a, b), stadium)
} else {
    // the boss frustums from the stadium's top, their base the stadium's end circle there
    let r = R - H * tan(draft * pi() / 180.0);
    let top = frame([0.0, 0.0, H], up, [1.0, 0.0, 0.0]);
    // `discs` as asked: whole or halves. Merged, each break is where the stadium's line
    // meets the top's circle. For circle a's right-hand line that is not at `offset` along:
    // the drafted line moves along itself. With u the unit vector from its start
    // P = (o, -sqrt(R^2 - o^2)) to (L, -R), n its left normal, c = n.P, s0 = u.P and
    // d = H tan(draft), the moved line n.x = c + d meets the circle of radius R - d at
    // Q = (c + d) n + s u, s = s0 sqrt(1 - 2 d / (R - c)) on P's branch. (R - d)^2 - (c + d)^2
    // factors as (R - c)(R + c) (1 - 2 d / (R - c)) and s0^2 = (R - c)(R + c), so no squares
    // cancel; at o = 1e-3 and 5 degrees Q.x = 0.000955255 (zzLZ).
    // Pieces: the waist has a groove at the top and meets no boss there, so nothing fixes a
    // top joint. Each break keeps the polar angle of the base's break: a_at, -90 and 90, the
    // generators cones = through breaks along.
    let px = offset;
    let py = -sqrt((R - offset) * (R + offset));
    let c = -uy * px + ux * py;
    let s0 = ux * px + uy * py;
    let d = H * tan(draft * pi() / 180.0);
    let s = s0 * sqrt(1.0 - 2.0 * d / (R - c));
    let qx = (c + d) * -uy + s * ux;
    let qy = (c + d) * ux + s * uy;
    let ra_at = if construction == "merged" { atan2(qy, qx) * 180.0 / pi() } else { a_at };
    let ta = if discs == "whole" { disc([0.0, 0.0], r) } else { disc([0.0, 0.0], r, [ra_at, 90.0]) };
    let tb = if discs == "whole" { disc([L, 0.0], r) } else { disc([L, 0.0], r, [-90.0, 90.0]) };
    let a = tapered(top, ta, rise, draft);
    let b = tapered(top, tb, rise, draft);
    union(stadium, union(a, b))
};
// No sliver: the gate on the unblended body.
// (with discs = halves and rise > 0 each cone stays two faces: the outer half, and the inner
// half's piece above the top, 10)
// (construction = pieces, drafted: the waist and both bosses apart but for the bottom arcs, 12;
// with halved discs from the base (cones through) each cone two faces, 14. With cones above
// the pieces' own discs, whole, run up to the top and the halved frustums on them share
// their cone and circle, so each cone is one face again, 12: the count follows the discs
// that enter the union, PF6094)
let pieces_faces = if discs == "halves" && (rise == 0.0 || cones == "through") { 14 } else { 12 };
let unblended = if construction == "pieces" && draft > 0.0 {
    pieces_faces
} else if rise == 0.0 {
    6
} else if discs == "halves" {
    10
} else {
    8
};
expect(body, #{ check: "clean", faces: unblended });
show(body);

if split == "cones" {
    if rise <= 0.0 || cones != "through" {
        throw "split = cones needs rise > 0 and cones through";
    }
    // a block over the middle from the top's level up: its x = 0 and x = L faces cut each
    // cone along its generators at +-90 deg (below the top those are the walls' tangent
    // edges already); its bottom lies on the top face, its top on the bosses' caps (both
    // plane on plane, cutting nothing) and its other faces miss the body
    let cut = box(frame([0.0, -2.0 * R, H], up, [1.0, 0.0, 0.0]), L, 4.0 * R, rise);
    body = imprint(body, cut);
    expect(body, #{ check: "clean" });
    show(body);
}

if fillet1 == "on" {
    // the right-hand wall: through (L, -R, 0), its outward normal (uy, -ux) leaning in by the
    // draft ((0, -1) at offset 0); the y = +R wall the mirror of the untilted one
    let t = tan(draft * pi() / 180.0);
    let right = meeting(body, [L, -R, 0.0], [uy, -ux, t], [0.0, 0.0, H], up);
    let left = meeting(body, [L, R, 0.0], [0.0, 1.0, t], [0.0, 0.0, H], up);
    let edges = if side == "right" { [right] } else if side == "left" { [left] } else { [right, left] };
    let out = round(body, edges, 3.0);
    // the round adds one face per side and nothing else: each end is trimmed by its cone, and
    // the cone face the round bares below the top grows over it (PF6036: no end patch)
    if split == "none" {
        // the unblended body's count (the same discs, the same base) and one face per side
        // (pieces: the waist's wall-top edge ends at its arc walls, which trim the round)
        let n = unblended + (if side == "both" { 2 } else { 1 });
        expect(out, #{ check: "clean", faces: n });
    } else {
        expect(out, #{ check: "clean" });
    }
    show(out);
}

if blend != "none" {
    // the stadium top's outline: the side walls' top edges (convex) and, with rise > 0,
    // the arcs where the top meets the bosses (concave), round each boss and back out
    let edges = in_plane(stadium, [0.0, 0.0, H], up);
    let out = if blend == "round" { round(body, edges, size) } else { chamfer(body, edges, size) };
    expect(out, #{ check: "clean" });
    show(out);
}

sweep("grid", #{
    rise: [10.0, 20.0],
    offset: [0.0, 0.000001, 0.00001, 0.00007461253125413648, 0.001],
    cones: ["through", "above"],
});

gate(#{ rise: 10.0 });
gate(#{ rise: 0.0 });
gate(#{ rise: 10.0, offset: 0.00007461253125413648 });
gate(#{ rise: 10.0, blend: "round", size: 1.0 });
gate(#{ rise: 10.0, blend: "chamfer", size: 1.0 });
gate(#{ rise: 0.0, blend: "round", size: 1.0 });
gate(#{ rise: 10.0, offset: 0.00007461253125413648, fillet1: "on" });
gate(#{ rise: 10.0, offset: 0.00007461253125413648, construction: "pieces" });
gate(#{ rise: 10.0, split: "cones", fillet1: "on" });
gate(#{ rise: 10.0, offset: 0.00007461253125413648, discs: "halves", fillet1: "on" });
gate(#{ rise: 10.0, discs: "halves", fillet1: "on", side: "both" });
gate(#{ rise: 10.0, cones: "above", discs: "halves" });
gate(#{ rise: 10.0, cones: "above", discs: "halves", construction: "pieces" });
gate(#{ rise: 10.0, cones: "above", discs: "halves", construction: "pieces", fillet1: "on" });
