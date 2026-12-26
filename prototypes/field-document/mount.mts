// Written for SCX. Dedicated one-mount documents, never in-place edits.
import {execFileSync} from "node:child_process";
import {createHash} from "node:crypto";
import {linkSync, mkdtempSync, readFileSync, rmSync, writeFileSync} from "node:fs";
import {tmpdir} from "node:os";
import {dirname, join, resolve} from "node:path";
import {fileURLToPath} from "node:url";
import {mount, volume} from "../field-ts/mount.ts";

const key = "org.tangency.scx.mount";
const param = "scx_gap";
const mesher = "field-document/v1";
const cli = process.env.SOLIDCRAFT_CLI || "solidcraft-cli";
const suffix = process.platform === "win32" ? ".exe" : "";
const binary = fileURLToPath(new URL("./target/release/field-document"+suffix,import.meta.url));
const sha = (bytes:Uint8Array|string) => createHash("sha256").update(bytes).digest("hex");
const step = (command:string,params:object={}) => ({command,params});

function withTemp<T>(run:(dir:string)=>T, parent=tmpdir()):T {
  const dir=mkdtempSync(join(parent,"scx-doc-"));
  try { return run(dir); }
  finally { rmSync(dir,{recursive:true,force:true}); }
}

function run(dir:string,steps:object[],args:string[]) {
  const result=execFileSync(cli,["run","-","--results","--quiet","--fail-on-import-warnings",...args],
      {cwd:dir, input:JSON.stringify(steps),encoding:"utf8",timeout:60000,maxBuffer:4<<20});
  const rows=JSON.parse(result);
  if (!Array.isArray(rows) || rows.length!==steps.length) throw Error("incomplete CLI result");
  return rows;
}

function recipe(gap:number) {
  const graph=mount(gap);
  const header=Buffer.from(graph.subarray(0,4)).toString("ascii");
  return {kind:"mount",version:1,gap,units:"mm",mesher,volume,
          graph:{header,version:graph[4],sha256:sha(graph)}};
}

// The embedded recipe is data. Never execute or read paths supplied in metadata.
export function inspect(path:string) {
  return withTemp(dir=>{
    const [doc,params,tree]=run(dir,[step("document.metadata"),step("parameters.list"),step("component.list")],
      ["--in",resolve(path),"--out","check.obj"]);
    const record=doc.metadata[key];
    if (record?.kind!=="mount" || record.version!==1 || record.units!=="mm")
      throw Error("missing or unsupported SCX mount recipe");
    const p=params.parameters.find((p:{name:string})=>p.name===param);
    if (!p || p.unit!=="mm" || p.error || !Number.isFinite(p.value) || p.value<0 || p.value>2)
      throw Error("expected scx_gap in [0,2] mm");
    const fresh=recipe(record.gap);
    const stale:string[]=[];
    if (record.graph?.sha256!==fresh.graph.sha256 || record.graph?.header!==fresh.graph.header ||
        record.graph?.version!==fresh.graph.version) stale.push("graph");
    if (record.mesher!==mesher || ["min","max","tolerance"].some(k=>
         JSON.stringify(record.volume?.[k])!==JSON.stringify(volume[k as keyof typeof volume])))
      stale.push("sampling");
    if (record.gap!==p.value) stale.push("parameter");
    if (!tree.components.some((c:{id:number})=>c.id===record.component) ||
        record.meshSha256!==sha(readFileSync(join(dir,"check.obj")))) stale.push("preview");
    return {gap:p.value,record,stale};
  });
}

export function make(gap:number,out:string) {
  const base=recipe(gap);
  return withTemp(dir=>{
    const mesh=execFileSync(binary,[...volume.min,...volume.max,volume.tolerance].map(String),
        {input:mount(gap),timeout:60000,maxBuffer:32<<20});
    writeFileSync(join(dir,"mount.obj"),mesh);
    const [inserted,parameter]=run(dir,[
      step("file.insert_mesh",{path:"mount.obj",name:"SCX mount",units:"mm",origin:false}),
      step("parameters.add",{name:param,expression:gap+" mm"})
    ],["--save","base.sc","--out","display.obj"]);
    if (inserted.warnings.length || inserted.created_bodies.length!==1 || parameter.value!==gap)
      throw Error("unexpected import or rounded parameter");
    const value={...base,component:inserted.component,meshSha256:sha(readFileSync(join(dir,"display.obj")))};
    run(dir,[step("document.metadata.set",{key,value})],["--in","base.sc","--save","mount.sc"]);
    const source=join(dir,"mount.sc");
    const checked=inspect(source);
    if (checked.stale.length || checked.gap!==gap) throw Error("round-trip mismatch");
    // Create the destination entry only after verification. A hard link
    // cannot overwrite an existing file. Staging beside it keeps both
    // names on the same volume, even with a different system temp drive.
    linkSync(source,resolve(out));
    return checked;
  },dirname(resolve(out)));
}

export function rebuild(path:string,out:string) {
  const old=inspect(path);
  if (old.stale.includes("preview")) throw Error("preview or component changed, refusing rebuild");
  return make(old.gap,out);
}

if (process.argv[1] && resolve(process.argv[1])===fileURLToPath(import.meta.url)) {
  const [mode,input,out,...extra]=process.argv.slice(2);
  if (extra.length || !input || (mode==="inspect" ? !!out : !out) ||
      !["create","inspect","rebuild"].includes(mode))
    throw Error("create GAP_MM NEW.sc | inspect INPUT.sc | rebuild INPUT.sc NEW.sc");
  const result=mode==="inspect"?inspect(input):mode==="create"?make(Number(input),out):rebuild(input,out);
  console.log(JSON.stringify(result,null,2));
}
