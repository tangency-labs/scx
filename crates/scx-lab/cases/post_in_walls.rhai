// Written for solidcorex. Apache-2.0.
// Asked for by a maintainer (2026-12-27): a round post standing on a floor with walls around it,
// close to one wall, to a corner, or to all four walls, and the walls' inside edges rounded (or
// chamfered) until the blend runs into the post. A user expects the post to keep its place and the
// blend to stop at it.
//
// The room is `w` by `d` between walls 4 thick and `h` high; `walls` leaves out the wall at +x
// (three) and the one at +y too (two). The post stands `gap_x` from the wall at -x and `gap_y` from
// the wall at -y, so w = 2 post_r + 2 gap_x brings it as close to the wall at +x. `edges` picks the
// walls' feet, their upright inside corners, or both; `where` all of them or those of the corner
// the post stands in.
//
// What the sliders change:
//   a foot reaches the post past r = the gap; past the gaps on four sides the floor falls apart
//   into the four corners;
//   a post lower than r is partly under the foot's round;
//   a corner's round between equal gaps reaches the post past r = post_r + 3.414 gap, and passes
//   over a post lower than the walls.
//
// The volume expected is an integral over the height of what the blend adds to the room's plan,
// less what of it lies in the post (none of it from a kernel). Where three equal rounds meet in a
// corner of the floor the ball rests in it; three equal chamfers run on until they meet. The
// allowance, 0.001 mm^3, is for the integral.

describe("post_in_walls", "A round post on a floor between walls, close to one, two, three or all four of them, and the walls' inside edges blended until the blend runs into the post");

let w      = param("w", 14.0, #{ min: 4.0, max: 40.0, unit: "mm" });
let d      = param("d", 14.0, #{ min: 4.0, max: 40.0, unit: "mm" });
let h      = param("h", 10.0, #{ min: 1.0, max: 20.0, unit: "mm" });
let post_r = param("post_r", 6.0, #{ min: 0.5, max: 15.0, unit: "mm" });
let post_h = param("post_h", 14.0, #{ min: 0.5, max: 25.0, unit: "mm" });
let gap_x  = param("gap_x", 1.0, #{ min: 0.05, max: 20.0, unit: "mm" });
let gap_y  = param("gap_y", 1.0, #{ min: 0.05, max: 20.0, unit: "mm" });
let r      = param("r", 2.0, #{ min: 0.1, max: 12.0, unit: "mm" });
let walls  = choice("walls", "four", ["four", "three", "two"]);
let edges  = choice("edges", "feet", ["feet", "corners", "both"]);
let at     = choice("where", "all", ["all", "near"]);
let blend  = choice("blend", "round", ["round", "chamfer", "none"]);

// Gauss-Legendre, ten points, over the pieces between `cuts`.
fn sum(f, a, b, cuts) {
    let node = [0.14887433898163122, 0.4333953941292472, 0.6794095682990244, 0.8650633666889845, 0.9739065285171717];
    let weight = [0.29552422471475287, 0.26926671930999635, 0.21908636251598204, 0.1494513491505806, 0.06667134430868814];
    let ends = [a, b];
    for c in cuts { if c > a && c < b { ends.push(c); } }
    ends.sort();
    let total = 0.0;
    for i in 1..ends.len() {
        let mid = (ends[i] + ends[i - 1]) / 2.0;
        let half = (ends[i] - ends[i - 1]) / 2.0;
        if half > 1e-12 {
            for k in 0..5 {
                total += half * weight[k] * (f.call(mid - half * node[k]) + f.call(mid + half * node[k]));
            }
        }
    }
    total
}

let t = 4.0;
let wide = if walls == "four" { w } else { w + t };     // the floor's plan, to the block's side
let deep = if walls == "two" { d + t } else { d };
let cx = gap_x + post_r;
let cy = gap_y + post_r;
if cx + post_r > wide { throw `the post does not fit: gap_x + 2 post_r is ${cx + post_r}, the floor is ${wide} wide`; }
if cy + post_r > deep { throw `the post does not fit: gap_y + 2 post_r is ${cy + post_r}, the floor is ${deep} deep`; }

let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];
let block = box(frame([-t, -t, -t], up, x), w + 2.0 * t, d + 2.0 * t, h + t);
let room = box(frame([0.0, 0.0, 0.0], up, x),
    if walls == "four" { w } else { w + t + 1.0 }, if walls == "two" { d + t + 1.0 } else { d }, h + 1.0);
let body = union(subtract(block, room), cylinder(frame([cx, cy, -1.0], up, x), post_r, post_h + 1.0));
let volume = (w + 2.0 * t) * (d + 2.0 * t) * (h + t) - wide * deep * h + pi() * post_r * post_r * post_h;
let faces = if walls == "four" { 13 } else if walls == "three" { 12 } else { 11 };
expect(body, #{ check: "clean", faces: faces, volume: [volume, 0.00001] });
show(body);

if blend != "none" {
    let far_x = walls == "four" && at == "all";
    let far_y = walls != "two" && at == "all";
    let feet = [[0.0, deep / 2.0, 0.0], [wide / 2.0, 0.0, 0.0]];
    let uprights = [[0.0, 0.0, h / 2.0]];
    if far_x { feet.push([w, deep / 2.0, 0.0]); uprights.push([w, 0.0, h / 2.0]); }
    if far_y { feet.push([wide / 2.0, d, 0.0]); uprights.push([0.0, d, h / 2.0]); }
    if far_x && far_y { uprights.push([w, d, h / 2.0]); }
    let picked = if edges == "feet" { feet } else if edges == "corners" { uprights } else { feet + uprights };
    let out = if blend == "round" { round(body, edges_at(picked), r) } else { chamfer(body, edges_at(picked), r) };

    let is_round = blend == "round";
    // The open plan: the walls picked stand `f` further in, its corners there cut back by `c`.
    let plan = |f, c, with_post| {
        let x1 = if far_x { w - f } else { wide };
        let y1 = if far_y { d - f } else { deep };
        let corner = if is_round { (1.0 - pi() / 4.0) * c * c } else { c * c / 2.0 };
        let filled = wide * deep - (x1 - f) * (y1 - f) + uprights.len() * corner;
        if !with_post { return filled; }
        let cut = |u| if u >= c { 0.0 } else if is_round { c - sqrt(max(0.0, c * c - (c - u) * (c - u))) } else { c - u };
        let xs = [f, f + c, x1, x1 - c];
        for y in [f, y1] {
            let q = post_r * post_r - (y - cy) * (y - cy);
            if q > 0.0 { xs.push(cx - sqrt(q)); xs.push(cx + sqrt(q)); }
        }
        // where the post's circle crosses the corners' arcs or slants
        if c > 0.0 {
            for i in 0..2 {
                for j in 0..2 {
                    let sx = if i == 0 { 1.0 } else { -1.0 };
                    let sy = if j == 0 { 1.0 } else { -1.0 };
                    let ux = (if i == 0 { f } else { x1 }) - cx;
                    let uy = (if j == 0 { f } else { y1 }) - cy;
                    let along = 0.0;
                    if is_round {
                        ux += sx * c; uy += sy * c;
                        let far = hypot(ux, uy);
                        if far > 1e-9 { along = (post_r * post_r - c * c + far * far) / (2.0 * far); ux /= far; uy /= far; }
                    } else {
                        along = (sx * ux + sy * uy + c) / sqrt(2.0);
                        ux = sx / sqrt(2.0); uy = sy / sqrt(2.0);
                    }
                    let q = post_r * post_r - along * along;
                    if q > 0.0 { xs.push(cx + along * ux - sqrt(q) * uy); xs.push(cx + along * ux + sqrt(q) * uy); }
                }
            }
        }
        let turns = [];
        for v in xs { let s = (v - cx) / post_r; if s > -1.0 && s < 1.0 { turns.push(asin(s)); } }
        let open = sum(|s| {
            let v = cx + post_r * sin(s);
            let k = post_r * cos(s);
            if v <= f || v >= x1 { return 0.0; }
            let near = cut.call(v - f);
            let far = if far_x { cut.call(x1 - v) } else { 0.0 };
            let low = f + max(near, far);
            let high = y1 - if far_y { max(near, far) } else { 0.0 };
            k * max(0.0, min(high, cy + k) - max(low, cy - k))
        }, -pi() / 2.0, pi() / 2.0, turns);
        filled - (pi() * post_r * post_r - open)
    };
    let from = 0.0;
    if edges != "corners" {
        // by the angle a round has turned, z = r (1 - cos a), or by z itself; cut where the foot
        // reaches the post's sides, where its corners reach it, and at the post's top
        let reach = [gap_x, gap_y];
        if far_x { reach.push(w - cx - post_r); }
        if far_y { reach.push(d - cy - post_r); }
        for a in [cx, w - cx] {
            for b in [cy, d - cy] {
                let q = 2.0 * post_r * post_r - (a - b) * (a - b);
                if q > 0.0 { reach.push((a + b - sqrt(q)) / 2.0); }
            }
        }
        let both = edges == "both";
        if is_round {
            let cuts = [pi() / 4.0];
            for v in reach { if v < r { cuts.push(asin(1.0 - v / r)); } }
            if post_h < r { cuts.push(acos(1.0 - post_h / r)); }
            volume += sum(|a| {
                let z = r * (1.0 - cos(a));
                let c = r * sin(a);
                plan.call(r - c, if both { c } else { 0.0 }, z < post_h) * r * sin(a)
            }, 0.0, pi() / 2.0, cuts);
        } else {
            let cuts = [r / 2.0, post_h];
            for v in reach { cuts.push(r - v); }
            volume += sum(|z| plan.call(r - z, if both { max(0.0, 2.0 * z - r) } else { 0.0 }, z < post_h), 0.0, r, cuts);
        }
        from = r;
    }
    if edges != "feet" {
        let beside = max(0.0, min(h, post_h) - from);
        volume += plan.call(0.0, r, true) * beside + plan.call(0.0, r, false) * (h - from - beside);
    }
    expect(out, #{ check: "clean", volume: [volume, 0.001] });
    show(out);
}

sweep("reach", #{ r: [0.5, 1.0, 1.5, 2.0, 3.0, 4.0], gap_x: [0.3, 1.0], post_h: [1.0, 14.0] });
sweep("corner", #{ w: [30.0], d: [30.0], edges: ["corners"], gap_x: [0.3], gap_y: [0.3, 1.0], r: [5.0, 7.0, 8.0, 10.0], post_h: [5.0, 14.0] });
gate(#{});
