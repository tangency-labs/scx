// Written for solidcorex. Apache-2.0.
// Two offset bearing seats on one foot. The stock cylinders have no shared
// edge. At z = common/2 pick A at (a,0) and B at (pitch-b,0), opposite
// their seams. For the two sides use hints (x,+neck) and (x,-neck).
// No edge rounding: "bridge" is the target section for two face fillets.
// Their axes (x,+y) and (x,-y) are a+r and b+r from the boss axes.
// Each contact is on the line of centres. Both fillets end at the lower rim.
//
// A through window in the gap opens the neck first at its centre and
// then across its full width. The bosses remain connected by the foot.

describe("boss_bridge", "Bearing seats without a shared edge: twin tangent arcs, unequal rims and a window through the neck");

let b = param("right_radius", 10.0, #{ min: 10.0, max: 14.0, unit: "mm" });
let gap = param("gap", 8.0, #{ min: 4.0, max: 10.0, unit: "mm" });
let r = param("ball", 9.0, #{ min: 7.0, max: 14.0, unit: "mm" });
let rise = param("rise", 4.0, #{ min: -8.0, max: 8.0, unit: "mm" });
let reach = param("reach", 0.5, #{ min: -1.0, max: 2.0, unit: "sag" });
let stage = choice("stage", "bridge", ["stock", "bridge", "window"]);

let a = 12.0;
let pitch = a + gap + b;
let ha = 24.0;
let hb = ha + rise;
let common = if ha < hb { ha } else { hb };
let up = [0.0, 0.0, 1.0];
let east = [1.0, 0.0, 0.0];
let west = [-1.0, 0.0, 0.0];
let base = frame([0.0, 0.0, 0.0], up, east);
let foot = box(frame([-20.0, -22.0, -6.0], up, east), pitch + 40.0, 44.0, 6.0);
let boss_a = cylinder(frame([0.0, 0.0, 0.0], up, west), a, ha);
let boss_b = cylinder(frame([pitch, 0.0, 0.0], up, east), b, hb);
let stock = union(union(foot, boss_a), boss_b);
let volume = (pitch + 40.0) * 44.0 * 6.0 + pi() * (a * a * ha + b * b * hb);
expect(stock, #{ check: "clean", solids: 1, volume: [volume, 0.001] });
show(stock);

if stage != "stock" {
    let x = (pitch * pitch + (a - b) * (a + b + 2.0 * r)) / (2.0 * pitch);
    let y = sqrt((a + r - x) * (a + r + x));
    let neck = y - r;
    if neck <= 0.0 { throw "The two rolling balls leave no web"; }
    let xa = a * x / (a + r);
    let xb = b * (pitch - x) / (b + r);
    let ya = a * y / (a + r);
    let yb = b * y / (b + r);
    let alpha = atan2(y, x);
    let beta = atan2(y, pitch - x);
    let gamma = pi() - alpha - beta;
    // CCW: lower fillet, long right arc, upper fillet, long left arc.
    let sag = r * (1.0 - cos(gamma / 2.0));
    let outline = arcs([[xa, -ya], [pitch - xb, -yb], [pitch - xb, yb], [xa, ya]],
                       [sag, -(b + xb), sag, -(a + xa)]);
    let joined = union(foot, extruded(base, outline, common));
    if rise > 0.0 {
        joined = union(joined, cylinder(frame([pitch, 0.0, common], up, east), b, rise));
    } else if rise < 0.0 {
        joined = union(joined, cylinder(frame([0.0, 0.0, common], up, west), a, -rise));
    }
    // Twice the area of the triangle of centres less its three sectors.
    let fill = pitch * y - a * a * alpha - b * b * beta - r * r * gamma;
    let total = volume + common * fill;
    expect(joined, #{ check: "clean", solids: 1, volume: [total, 0.001] });
    show(joined);

    if stage == "window" {
        // The window stays strictly between the two discs. At abscissa
        // x+u the bridge half-width is y - sqrt(r^2-u^2).
        let t = 0.18 * gap;
        let step = r - sqrt(r * r - t * t);
        let s = neck + reach * step;
        let cut = box(frame([x - t, -s, -7.0], up, east), 2.0 * t, 2.0 * s, common + 8.0);
        let done = subtract(joined, cut);
        // q is the half-width where the tool cuts all the way through
        // the web. Integrate the lesser of s and the bridge half-width.
        let q = if reach < 0.0 { 0.0 } else if reach >= 1.0 { t } else {
            sqrt((s - neck) * (r + y - s))
        };
        let sector = (q * sqrt(r * r - q * q) + r * r * asin(q / r)) / 2.0;
        let removed = 4.0 * (6.0 * t * s + common * (q * y - sector + (t - q) * s));
        // At zero the sides just meet the walls of the cut.
        if reach != 0.0 {
            expect(done, #{ check: "clean", solids: 1, volume: [total - removed, 0.001] });
        }
        show(done);
    }
}

sweep("rims", #{ rise: [-4.0, 0.0, 4.0], right_radius: [10.0, 12.0, 14.0], stage: ["bridge"] });
sweep("window", #{ stage: ["window"], reach: [-0.5, 0.0, 0.5, 1.5], ball: [7.0, 14.0] });
gate(#{ stage: "stock" });
gate(#{});
gate(#{ rise: 0.0, right_radius: 12.0 });
gate(#{ rise: -4.0, gap: 10.0, ball: 7.0 });
gate(#{ stage: "window", reach: -0.5 });
gate(#{ stage: "window", reach: 0.5 });
gate(#{ stage: "window", reach: 1.5 });
