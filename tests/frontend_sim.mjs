import fs from "node:fs";
import vm from "node:vm";
import assert from "node:assert";

const appSrc = fs.readFileSync(new URL("../frontend/app.js", import.meta.url), "utf8");
const elements = new Map();
const timers = [];
function makeEl(id) {
  const classes = new Set();
  return {
    id, value: "", textContent: "", innerHTML: "", disabled: false, files: [],
    style: {}, dataset: {}, checked: false, hidden: false,
    classList: {
      add: (...c) => c.forEach(x => classes.add(x)),
      remove: (...c) => c.forEach(x => classes.delete(x)),
      toggle: (c, v) => (v === undefined ? (classes.has(c) ? classes.delete(c) : classes.add(c)) : v ? classes.add(c) : classes.delete(c)),
      contains: c => classes.has(c),
    },
    addEventListener() {}, setAttribute() {}, removeAttribute() {}, getAttribute() { return null; },
    replaceChildren() {}, appendChild() {}, remove() {}, focus() {}, click() {}, blur() {}, scrollIntoView() {},
    querySelectorAll() { return []; }, getBoundingClientRect() { return { left: 0, top: 0, width: 100, height: 100 }; },
    querySelector() { return makeEl(id + "_child"); },
    closest() { return { classList: { add() {}, remove() {}, toggle() {} } }; },
    parentElement: { setAttribute() {} },
    reportValidity() { return true; },
  };
}
const sandbox = {
  console,
  document: {
    getElementById(id) { if (!elements.has(id)) elements.set(id, makeEl(id)); return elements.get(id); },
    querySelectorAll() { return []; },
  },
  window: null,
  alert(msg) { sandbox.alerts.push(msg); },
  alerts: [],
  fetch: async () => ({ ok: true, status: 200, json: async () => ({ jobs: [] }) }),
  setTimeout: (fn, ms) => { timers.push({ fn, ms }); return timers.length; },
  clearTimeout() {},
  AbortSignal,
  AbortController,
  URLSearchParams,
  FormData,
  Number,
  Promise,
};
sandbox.addEventListener = () => {};
sandbox.window = sandbox;
vm.createContext(sandbox);
vm.runInContext(appSrc, sandbox);

function resetState() {
  vm.runInContext("state.job = state.dock = null; state.jobTimer = null; state.dockTimer = null; state.hotspotIds.clear(); state.upload = null; state.dockDetails = {}; state.dockings = [];", sandbox);
  timers.length = 0;
  sandbox.alerts.length = 0;
}
const jsonResp = (obj, ok = true, status = 200) => ({ ok, status, json: async () => obj });

// 1. Switching/clearing drafts clears previous ligand inputs.
resetState();
sandbox.document.getElementById("dockFile").value = "old.sdf";
sandbox.document.getElementById("dockSmiles").value = "CCO";
vm.runInContext("clearPreviousResults()", sandbox);
assert.equal(sandbox.document.getElementById("dockFile").value, "");
assert.equal(sandbox.document.getElementById("dockSmiles").value, "");

// 2. History restores legacy hotspot_atom_ids and all four parameter inputs.
resetState();
vm.runInContext("displayUpload = async () => {};", sandbox);
const jobB = {
  id: "job_B", status: "completed", phase: "completed", progress: 100, message: "",
  params: { hotspot_atom_ids: [4, 9], length_min: 33, length_max: 77, num_designs: 5, seed: 123 },
  substrate: { upload_id: "up1" }, results: [], timings: {},
};
sandbox.fetch = async (url) => {
  if (String(url).includes("/api/uploads/")) return jsonResp({ atoms: [] });
  if (String(url).includes("/dockings")) return jsonResp({ dockings: [] });
  if (String(url) === "/api/jobs/job_B") return jsonResp(jobB);
  return jsonResp({ jobs: [] });
};
await vm.runInContext('loadJobIntoView("job_B")', sandbox);
assert.equal(sandbox.state.job.id, "job_B");
assert.deepEqual([...sandbox.state.hotspotIds].sort((a, b) => a - b), [4, 9]);
assert.equal(sandbox.document.getElementById("lengthMin").value, 33);
assert.equal(sandbox.document.getElementById("lengthMax").value, 77);
assert.equal(sandbox.document.getElementById("numDesigns").value, 5);
assert.equal(sandbox.document.getElementById("seedInput").value, 123);

// 3. Late response from job A must not overwrite job B after switching.
resetState();
let resolveA;
const pA = new Promise(r => { resolveA = r; });
sandbox.fetch = (url) => {
  const u = String(url);
  if (u === "/api/design") return pA;
  if (u === "/api/jobs") return Promise.resolve(jsonResp({ jobs: [] }));
  if (u === "/api/jobs/job_B") return Promise.resolve(jsonResp(jobB));
  if (u.includes("/api/uploads/")) return Promise.resolve(jsonResp({ atoms: [] }));
  if (u.includes("/dockings")) return Promise.resolve(jsonResp({ dockings: [] }));
  if (u === "/api/jobs/job_A") return Promise.resolve(jsonResp({ id: "job_A", status: "running", phase: "generating", progress: 10, substrate: {}, params: {} }));
  return Promise.resolve(jsonResp({}));
};
vm.runInContext(`state.upload = {upload_id: "up1"}; state.hotspotIds.add(1); document.getElementById("lengthMin").value = 60; document.getElementById("lengthMax").value = 100; document.getElementById("numDesigns").value = 2; document.getElementById("seedInput").value = 42;`, sandbox);
const callA = vm.runInContext("startDesign()", sandbox);
vm.runInContext('loadJobIntoView("job_B")', sandbox);
await Promise.resolve();
resolveA(jsonResp({ job: { id: "job_A", status: "running", phase: "generating", progress: 10, substrate: {}, params: {} } }));
await callA;
await new Promise(r => setTimeout(r, 20));
assert.equal(sandbox.state.job.id, "job_B", "late response from A overwrote B");

// 4. Permanent 404 polling error stops automatic retries.
resetState();
timers.length = 0;
sandbox.fetch = async () => jsonResp({ detail: "任务不存在" }, false, 404);
vm.runInContext('state.job = { id: "job_gone", status: "running", phase: "generating", progress: 5 };', sandbox);
await vm.runInContext('pollTask("job")', sandbox);
await new Promise(r => setTimeout(r, 20));
assert.equal(timers.length, 0, "polling kept retrying after permanent 404");
assert.ok(sandbox.document.getElementById("jobSync").textContent.includes("无法继续同步"));

console.log("frontend simulation ok");
