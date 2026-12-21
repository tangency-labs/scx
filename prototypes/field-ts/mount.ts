// Written for solidcorex. Dimensions in mm. Geometry operations run in SCX.
import {FieldGraph} from "./field.ts";

export function mount(gap: number) {
  if (!Number.isFinite(gap) || gap < 0 || gap > 2) throw new RangeError("gap must be 0 to 2 mm");
  const g = new FieldGraph();
  const [x,y,z] = g.xyz();
  const half = g.constant(2.5);
  const slab = g.binary("sub", g.unary("abs", z), half);
  function cylinder(offset: number, radius: number) {
    const dx = g.binary("sub", x, g.constant(offset));
    const r2 = g.binary("add",g.binary("mul",dx,dx),g.binary("mul",y,y));
    return g.binary("sub",g.unary("sqrt",r2),g.constant(radius));
  }
  let blank = cylinder(0, 13);
  const ear = g.box([0,0,0],[18,5,3]);
  blank = g.binary("union", blank, ear);
  let holes = cylinder(0, 8 + gap);
  for (const x of [-14,14]) holes = g.binary("union", holes, cylinder(x,1.65));
  return g.encode(g.binary("difference",g.binary("intersection",blank,slab),holes));
}
export const volume = {min:[-20.1,-15.1,-4.1],max:[20.1,15.1,4.1],tolerance:1.1} as const;
