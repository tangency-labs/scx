// Written for solidcorex. Apache-2.0.
// A sheet 30 by 20 cut by an upright sheet on x + y = span. Keep the
// piece at the origin. As the cut passes the two far corners a triangle
// becomes a quadrilateral, then a pentagon. Near either corner a short
// but real edge must survive. Both tool ends lie outside the panel.
// Kept area = (span^2 - max(span-20,0)^2 - max(span-30,0)^2) / 2.
describe("scarf_panel", "Trim a panel on the bias and carry the cut through both corners");

let span = param("span", 25.0, #{ min: 5.0, max: 45.0, unit: "mm" });
let op = choice("op", "trim", ["trim", "split"]);
let panel = sheet(frame([0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]), line(30.0), 20.0);
let h = sqrt(0.5);
let knife = sheet(frame([-5.0, span + 5.0, -2.0], [h, -h, 0.0], [h, h, 0.0]), line(60.0), 4.0);
let pick = [1.0, 1.0, 0.0];
let out = if op == "trim" { trim(panel, knife, [pick]) } else { split(panel, knife, pick) };
let sides = if span <= 20.0 { 3 } else if span <= 30.0 { 4 } else { 5 };
expect(out, #{ check: "clean", faces: 1, edges: sides, vertices: sides });
show(out);

sweep("corners", #{ span: [10.0, 19.999, 20.0, 20.001, 25.0, 29.999, 30.0, 30.001, 40.0], op: ["trim", "split"] });
gate(#{});
gate(#{ span: 10.0 });
gate(#{ span: 40.0, op: "split" });
