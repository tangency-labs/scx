// Written for solidcorex. Run with Node 24 and the official SolidCraft TypeScript SDK.
import {resolve, join} from "node:path";
import {pathToFileURL} from "node:url";
import {createInterface} from "node:readline";
import {mkdir, realpath} from "node:fs/promises";
import {insert, prepare, reopen} from "./adapter.ts";
import {mount, volume} from "./mount.ts";

const [sdk, cli, binary, output, ...options] = process.argv.slice(2);
if (!sdk || !cli || !binary || !output)
  throw new Error("usage: demo.mts SDK_SRC CLI PREVIEW_OBJ NEW_DIR [--live PORT | --reopen GRAPH | --interactive]");
const live = options[0] === "--live";
const interactive = live || options[0] === "--interactive";
const replay = options[0] === "--reopen";
if (options.length !== (live || replay ? 2 : interactive ? 1 : 0))
  throw new Error("invalid arguments");
const port = Number(options[1]);
if (live && (!Number.isInteger(port) || port <= 0 || port > 65535))
  throw new RangeError("invalid control port");

// Only the explicitly selected SDK is loaded. SCXF remains inert input.
const {McpClient} = await import(pathToFileURL(resolve(sdk, "mcp.ts")).href);
const root = resolve(output);
await mkdir(root);
const args = live ? ["--connect", "127.0.0.1:" + port] : ["--headless"];
const session = await McpClient.start(await realpath(cli), [...args, "--allow-path", root]);
const app = {run(command: string, params: Record<string, unknown>) {
  return session.callTool("execute", {command, params});
}};
let revision = 0;
async function show(gap: number, graph?: string) {
  const folder = join(root, "r" + (++revision));
  const result = graph ? await reopen(graph, folder, volume, resolve(binary))
                       : await prepare(mount(gap), folder, volume, resolve(binary));
  const label = graph ? "Reopened field" : "Gap " + gap + " mm";
  console.log(result.evidence);
  if (!result.evidence.endsWith("0 unresolved cells, closed preview true") ||
      !/^[0-9]+ triangles, 0 unresolved cells,/.test(result.evidence))
    throw new Error("mount preview is incomplete, refusing insertion");
  console.log(await insert(app, result, label + " - preview r" + revision));
  if (live) await app.run("view.fit", {});
  else await app.run("file.save", {path:join(folder, "preview.sc")});
}

try {
  if (interactive) {
    console.log("Enter a gap in mm (0 to 2) or quit. Each edit adds a separate preview component.");
    const lines = createInterface({input:process.stdin});
    try {
      for await (const line of lines) {
        if (line.trim() === "quit") break;
        if (!line.trim()) continue;
        try { await show(Number(line.trim())); }
        catch (error) { console.error(error); process.exitCode = 1; }
      }
    } finally { lines.close(); }
  } else await show(0.25, replay ? options[1] : undefined);
} finally { await session.close(); }
