// Written for solidcorex. The SDK owns transport and app authentication.
import {execFile} from "node:child_process";
import {open, writeFile, mkdir} from "node:fs/promises";
import {join, resolve} from "node:path";
import {promisify} from "node:util";
import type {Point} from "./field.ts";

const run = promisify(execFile);
export interface Viewport {
  run(command: string, params: Record<string, unknown>): Promise<unknown>;
}
export type Volume = {min: Point; max: Point; tolerance: number};
export type Preview = {graph: string; mesh: string; evidence: string};

/** A new directory for each revision keeps authoring independent of undo state. */
export async function prepare(bytes: Uint8Array, dir: string, box: Volume, binary: string,
                              signal?: AbortSignal): Promise<Preview> {
  const folder = resolve(dir);
  if (bytes.length > 8 * 1024 * 1024) throw new RangeError("oversized field");
  const params = [...box.min, ...box.max, box.tolerance];
  if (params.length !== 7 || !params.every(Number.isFinite) || box.tolerance <= 0)
    throw new RangeError("invalid sampling volume");
  await mkdir(folder);
  const graph = join(folder, "source.scxf");
  const mesh = join(folder, "preview.obj");
  await writeFile(graph, bytes, {flag:"wx"});
  const {stderr} = await run(binary, [graph, mesh, ...params.map(String)],
    {signal, timeout:120000, maxBuffer:65536});
  const evidence = stderr.trim();
  await writeFile(join(folder, "preview.json"),
    JSON.stringify({units:"mm", box, evidence, certified:false}, null, 2), {flag:"wx"});
  return {graph, mesh, evidence};
}

/** Append to the active design. Never undo another user's edits or convert a mesh to a solid. */
export async function insert(app: Viewport, preview: Preview, name: string) {
  return app.run("file.insert_mesh", {path:preview.mesh, name, units:"mm", origin:false});
}

/** Reopen the saved SCXF without evaluating any TypeScript from the document. */
export async function reopen(graph: string, dir: string, box: Volume, binary: string) {
  const handle = await open(graph, "r");
  try {
    const info = await handle.stat();
    if (!info.isFile() || info.size > 8 * 1024 * 1024) throw new RangeError("invalid field file");
    const buffer = Buffer.alloc(info.size + 1);
    let offset = 0;
    while (offset < buffer.length) {
      const {bytesRead} = await handle.read(buffer, offset, buffer.length - offset, offset);
      if (!bytesRead) break;
      offset += bytesRead;
    }
    if (offset !== info.size) throw new Error("field size changed during read");
    return prepare(buffer.subarray(0, offset), dir, box, binary);
  } finally { await handle.close(); }
}
