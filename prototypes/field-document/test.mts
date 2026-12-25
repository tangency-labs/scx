// Written for SCX. Integration test with the real SolidCraft CLI.
import assert from "node:assert/strict";
import {execFileSync} from "node:child_process";
import {mkdtempSync, rmSync, readFileSync, writeFileSync, existsSync} from "node:fs";
import {join} from "node:path";
import {tmpdir} from "node:os";
import {test} from "node:test";
import {inspect,make,rebuild} from "./mount.mts";

test("portable preview, stale edit, rebuild and refusal of mismatched geometry",()=>{
  const dir=mkdtempSync(join(tmpdir(),"scx-check-"));
  try {
    const path=(name:string)=>join(dir,name+".sc");
    const cli=process.env.SOLIDCRAFT_CLI || "solidcraft-cli";
    const first=make(0.25,path("original"));
    const original=readFileSync(path("original"));
    assert.deepEqual(first.stale,[]);
    execFileSync(cli,["run","--in",path("original"),"--param","scx_gap=0.75 mm","--save",path("edited"),"--quiet"]);
    assert.deepEqual(inspect(path("edited")).stale,["parameter"]);
    const next=rebuild(path("edited"),path("new"));
    assert.deepEqual(next.stale,[]);
    assert.equal(next.gap,.75);
    assert.notEqual(next.record.meshSha256,first.record.meshSha256);
    assert.notEqual(next.record.graph.sha256,first.record.graph.sha256);
    const alter=(record:object,name:string)=>execFileSync(cli,
      ["run","-","--in",path("original"),"--save",path(name),"--quiet"],
      {input:JSON.stringify([{command:"document.metadata.set",params:{key:"org.tangency.scx.mount",value:record}}])});
    alter({...first.record,meshSha256:next.record.meshSha256},"wrong");
    assert.throws(()=>rebuild(path("wrong"),path("refused")),/preview or component/);
    const extra=join(dir,"extra.obj");
    writeFileSync(extra,"v 50 0 0\nv 51 0 0\nv 50 1 0\nv 50 0 1\nf 1 3 2\nf 1 2 4\nf 2 3 4\nf 3 1 4\n");
    execFileSync(cli,["run","-","--in",path("original"),"--save",path("modified"),"--quiet"],
      {input:JSON.stringify([{command:"file.insert_mesh",params:{path:extra,name:"Extra",units:"mm",origin:false}}])});
    const modified=inspect(path("modified"));
    assert.deepEqual(modified.record,first.record);
    assert.deepEqual(modified.stale,["preview"]);
    assert.throws(()=>rebuild(path("modified"),path("blocked")),/preview or component/);
    assert.equal(existsSync(path("blocked")),false);
    alter({...first.record,graph:{header:"old"}},"old");
    assert.deepEqual(inspect(path("old")).stale,["graph"]);
    alter({...first.record,version:5},"future");
    assert.throws(()=>inspect(path("future")),/unsupported/);
    assert.throws(()=>make(0.25,path("original")),/EEXIST/);
    assert.throws(()=>make(-1,path("invalid")),RangeError);
    assert.deepEqual(readFileSync(path("original")),original);
  } finally { rmSync(dir,{recursive:true,force:true}); }
});
