// Written for solidcorex. Apache-2.0.
// A post (a cylinder of radius 10, height 20, on the z axis) with a bore of radius 2 along x in its
// side at height 12 (`opening` bore), or that bore and a second one, radius 1.5 at height 4, on the
// post's seam, which it cuts in two (two_bores, PF7087). The first bore's mouth is rounded or
// chamfered; the seam is turned `seam` degrees about z. With the seam at 14 degrees and r 1 the
// blend's band runs across the seam. The `opening` of the case post_cross_cut_seam until row PF10852.
// Expected: the volume does not depend on the seam, and scx's blend is split the same way at
// every seam (the pin as reference where it builds).

describe("post_side_bores", "A post with one or two bores in its side; the first bore's mouth blended, with the post's seam turned to every place beside and across it");

let seam  = param("seam", 14.0, #{ min: 0.0, max: 360.0, unit: "deg" });
let r     = param("r", 1.0, #{ min: 0.25, max: 3.0, unit: "mm" });
let blend = choice("blend", "round", ["none", "round", "chamfer"]);
let opening = choice("opening", "two_bores", ["bore", "two_bores"]);

let post = cylinder(frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [cos_deg(seam), sin_deg(seam), 0.0]), 10.0, 20.0);
let bore = cylinder(frame([5.0, 0.0, 12.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 2.0, 20.0);
let stock = post;
if opening == "two_bores" {
    let out = [cos_deg(seam), sin_deg(seam), 0.0];
    let from = [6.0 * out[0], 6.0 * out[1], 4.0];
    stock = subtract(stock, cylinder(frame(from, out), 1.5, 20.0));
}
let body = subtract(stock, bore);
expect(body, #{ check: "clean" });
show(body);

if blend != "none" {
    let out = if blend == "round" { round(body, between(post, bore), r) } else { chamfer(body, between(post, bore), r) };
    expect(out, #{ check: "clean" });
    show(out);
}

sweep("bores", #{ opening: ["bore", "two_bores"], seam: [0.0, 5.0, 11.0, 12.0, 14.0, 17.0, 30.0, 180.0], r: [0.5, 1.0], blend: ["round", "chamfer"] });

gate(#{});
