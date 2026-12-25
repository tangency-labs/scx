// Written for solidcorex. Apache-2.0.
// A 20 mm block with a post standing 7 out of its bottom; the post's end face pushed up by
// `push`, back into the block (PF7643, Brett's D129). Up to 7 the post gets shorter. Past 7,
// where its end is flush with the block's bottom, only the area picked goes on up, and cuts
// the block where the block is behind it.
// - `post` "beside": 12 x 12, 8 of its width past the block's side, up to 13 beside the block;
// - `post` "under": 6 x 6 below the middle of the bottom;
// - `hole` "above": a hole of radius 1.5 from the block's top down to 5 above its bottom, over
//   the 6 x 6 post, or over the 4 of the other post's width that is under the block;
// - `ends` "two": a second 4 x 4 post as long, its end pushed with the first by the same push.
//
// Expected, t = push past 7 (tests/post_pushed_back.rs derives them): beside, 10256 - 144 push
// up to 7, 9248 - 144 t past it, and from 20, where the part beside the block is gone,
// 7376 - 48 (push - 20); under, 8252 - 36 push and 8000 - 36 t. At 27 the cut is through.
// The default stops short of flush: past it solidcore refuses, and the viewer shows both.

describe("post_pushed_back", "A post on a block, its end pushed back past the face it stands on: only the picked area is cut into the block");

let push_by = param("push", 6.0, #{ min: 0.5, max: 28.0, unit: "mm" });
let post  = choice("post", "beside", ["beside", "under"]);
let hole  = choice("hole", "none", ["none", "above"]);
let ends  = choice("ends", "one", ["one", "two"]);
let how   = choice("how", "push", ["push", "offset"]);

let up = [0.0, 0.0, 1.0];
let across = [1.0, 0.0, 0.0];
let block = box(frame([-10.0, -10.0, -10.0], up, across), 20.0, 20.0, 20.0);
let first = if post == "beside" {
    box(frame([-18.0, -6.0, -17.0], up, across), 12.0, 12.0, 20.0)
} else {
    box(frame([-3.0, -3.0, -17.0], up, across), 6.0, 6.0, 7.0)
};
let body = union(block, first);
let picked = [face(first, "-z")];
if ends == "two" {
    let second = box(frame([5.0, -2.0, -17.0], up, across), 4.0, 4.0, 7.0);
    body = union(body, second);
    picked.push(face(second, "-z"));
}
if hole == "above" {
    let x = if post == "beside" { -8.0 } else { 0.0 };
    body = subtract(body, cylinder(frame([x, 0.0, -5.0], up, across), 1.5, 20.0));
}
expect(body, #{ check: "clean" });

let out = if how == "push" { push(body, picked, -push_by) } else { offset_faces(body, picked, -push_by) };
expect(out, #{ check: "clean" });
show(out);

sweep("flush", #{ push: [6.0, 6.99, 7.0, 7.01, 8.0, 13.0, 21.0, 27.0], post: ["beside", "under"], how: ["push", "offset"] });
gate(#{ push: 13.0 });
gate(#{ push: 13.0, post: "under" });
