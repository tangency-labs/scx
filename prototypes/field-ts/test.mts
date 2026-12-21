// Written for solidcorex.
import assert from "node:assert/strict";
import {test} from "node:test";
import {mkdtemp, writeFile, rm} from "node:fs/promises";
import {join, resolve} from "node:path";
import {tmpdir} from "node:os";
import {execFileSync} from "node:child_process";
import {FieldGraph, type Point} from "./field.ts";
import {mount} from "./mount.ts";

const query = resolve(process.env.SCX_QUERY ?? "target/release/examples/query");
async function sample(bytes: Uint8Array, points: Point[]) {
  const dir = await mkdtemp(join(tmpdir(),"field-"));
  try {
    const path = join(dir, "in.scxf");
    await writeFile(path, bytes);
    const input = Buffer.alloc(4 + 24*points.length);
    input.writeUInt32LE(points.length);
    points.flat().forEach((x,i) => input.writeDoubleLE(x,4+8*i));
    const output = execFileSync(query,[path],{input,timeout:10000});
    assert.equal(output.readUInt32LE(),0);
    assert.equal(output.length,4+points.length*8);
    return points.map((_,i) => output.readDoubleLE(4+8*i));
  } finally { await rm(dir, {recursive:true,force:true}); }
}
test("a larger bore removes material without changing the outside", async () => {
  const points:Point[] = [[8.5,0,0],[11,0,0],[14,0,0],[18.5,0,0],[10,0,3]];
  for (const gap of [0.25,0.75]) {
    const result = await sample(mount(gap),points);
    assert.deepEqual(result.map(x=>x<0),[gap<0.5,true,false,false,false]);
  }
});
test("rigid and Boolean nodes round-trip through the Rust evaluator",async()=>{
  const g = new FieldGraph();
  const ball = g.sphere([0,0,0],1);
  const moved = g.rigid(ball,[[0,-1,0],[1,0,0],[0,0,1]],[3,0,0]);
  const data = g.encode(g.binary("union",ball,moved));
  assert.equal(Buffer.from(data.subarray(0,4)).toString("ascii"),"SCFG");
  assert.equal(data[4],1);
  assert.deepEqual(await sample(data,[[0,0,0],[3,0,0],[1.5,0,0]]),[-1,-1,0.5]);
});
test("preserve all reference bits and reject stale handles and invalid data",()=>{
  const g = new FieldGraph();
  const data = g.encode(g.external(2n**64n-1n,2n**60n+3n));
  const view = new DataView(data.buffer);
  assert.equal(view.getBigUint64(14,true),2n**64n-1n);
  assert.equal(view.getBigUint64(22,true),2n**60n+3n);
  assert.throws(()=>g.external(-1n,0n));
  assert.throws(()=>g.encode(new FieldGraph().constant(7)));
  assert.throws(()=>g.constant(NaN));
  assert.throws(()=>mount(Infinity));
});
test("reject wrong arity even from untyped JS",()=>{
  const g = new FieldGraph();
  const a = g.constant(1);
  // @ts-expect-error Runtime check for JavaScript callers.
  assert.throws(()=>g.unary("add",a));
  // @ts-expect-error Runtime check for JavaScript callers.
  assert.throws(()=>g.binary("abs",a,a));
});
