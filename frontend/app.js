const MAX_DOCK_RESULTS = 20;
const state = {
  upload: null,
  hotspotIds: new Set(),
  job: null,
  jobTimer: null,
  selectedResults: new Set(),
  dock: null,
  dockTimer: null,
  viewer: null,
  uploadView: null,
  uploadModel: null,
  picking: false,
  spinning: false,
  sort: "screen_score",
  modalViewer: null,
  modalView: null,
  scene: null,
  dockings: [],
  dockDetails: {},
};

let actionToken = 0;
let uploadSeq = 0;
const $ = (id) => document.getElementById(id);
window.state = state;
const fmt = (v, digits=2) => (v === null || v === undefined || Number.isNaN(Number(v))) ? "—" : Number(v).toFixed(digits);
const esc = (s) => String(s ?? "").replace(/[&<>"]/g, c => ({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;"}[c]));

function showStep(n) {
  document.querySelectorAll(".step").forEach(el => {
    const active = Number(el.dataset.step) === n;
    el.classList.toggle("active", active);
    if (active) el.setAttribute("aria-current", "step");
    else el.removeAttribute("aria-current");
  });
  document.querySelectorAll(".step-pane").forEach(el => el.classList.toggle("active", el.id === "step" + n));
}

function fmtEta(sec) {
  if (!(sec > 0)) return "";
  sec = Math.max(0, Math.round(sec));
  const m = Math.floor(sec / 60), s = sec % 60;
  return "本阶段预计剩余 " + (m > 0 ? m + " 分 " : "") + s + " 秒";
}

function initViewers() {
  try {
    state.uploadView = createStructureView($("viewer"), {
      preview: $("preview"),
      onAtom(atom, click, x, y) {
        if (click) handleAtomClick(atom);
        showAtomTooltip(atom, x, y);
      },
      onLeave: hideAtomTooltip,
      reset: () => state.uploadView.reset()
    });
    state.viewer = state.uploadView.viewer;
  } catch (e) {
    $("viewerHint").textContent = "当前浏览器 WebGL 不可用，3D 视图无法渲染";
  }
}

async function checkHealth() {
  try {
    const r = await fetch("/api/health");
    const j = await r.json();
    const deps = j.dependencies || {};
    const ok = j.ok && j.ready !== false && (deps.rfd4 ?? j.rfd4) && (deps.vina ?? j.vina);
    $("serverStatus").className = "status-dot " + (ok ? "ok" : "bad");
    $("serverStatusText").textContent = ok ? "模型与对接工具就绪" : "工具状态异常";
  } catch (e) {
    $("serverStatus").className = "status-dot bad";
    $("serverStatusText").textContent = "服务不可用";
  }
}

// ---------------- upload & viewer ----------------
async function submitUpload(fd, busyText, failText) {
  const seq = ++uploadSeq;
  setUploadStatus(busyText);
  try {
    const r = await fetch("/api/upload", { method: "POST", body: fd });
    const j = await r.json();
    if (seq !== uploadSeq) return;
    if (!r.ok) throw new Error(j.detail || failText);
    await onUploadDone(j);
  } catch (e) {
    if (seq === uploadSeq) setUploadStatus("解析失败：" + e.message);
  }
}
async function uploadFile(file) {
  const fd = new FormData();
  fd.append("file", file);
  await submitUpload(fd, "正在解析分子文件…", "上传失败");
}
async function uploadSmiles() {
  const smi = $("smilesInput").value.trim();
  if (!smi) return;
  const fd = new FormData();
  fd.append("smiles", smi);
  await submitUpload(fd, "正在解析 SMILES…", "解析失败");
}
function setUploadStatus(t) {
  $("uploadResult").textContent = t;
  $("uploadResult").classList.toggle("error", t.startsWith("解析失败"));
}

function clearDrafts() {
  const fileEl = $("dockFile");
  const smiEl = $("dockSmiles");
  if (fileEl) fileEl.value = "";
  if (smiEl) smiEl.value = "";
}

function clearPreviousResults({keepHotspots = false} = {}) {
  clearTimeout(state.jobTimer);
  clearTimeout(state.dockTimer);
  state.job = state.dock = null;
  state.dockings = [];
  state.dockDetails = {};
  state.selectedResults.clear();
  clearDrafts();
  state.sort = "screen_score";
  const sortEl = $("resultSort");
  if (sortEl) sortEl.value = "screen_score";
  if (!keepHotspots) state.hotspotIds.clear();
  $("dockProgressCard").style.display = "none";
  $("resultList").replaceChildren();
  $("dockResults").replaceChildren();
  $("dockSelected").replaceChildren();
  $("btnToResults").classList.add("hidden");
  renderProgress("job", {}, "等待中");
  $("jobMessage").textContent = "—";
  $("jobEta").textContent = "";
  $("jobMeta").replaceChildren();
}

async function onUploadDone(u) {
  actionToken++;
  historyRequest?.abort();
  clearPreviousResults();
  $("historySelect").value = "";
  await displayUpload(u);
}

async function displayUpload(u) {
  state.upload = u;
  renderUploadSummary();
  renderHotspotPanel();
  $("btnToStep2").classList.remove("hidden");
  $("uploadResult").classList.remove("error");
  $("uploadResult").innerHTML =
    '<div class="ok">✓ 解析成功：' + esc(u.filename || "SMILES") + '</div>' +
    '<div>类型：<b>' + esc(u.substrate_type) + '</b> · 原子数：<b>' + (u.n_atoms || (u.atoms || []).length) + '</b>' +
    (u.smiles ? ' · SMILES：<code>' + esc(u.smiles) + '</code>' : '') + '</div>';
  $("preview").hidden = true;
  await loadUploadViewer(u);
}

function renderUploadSummary() {
  const u = state.upload;
  if (!u) { $("uploadSummary").innerHTML = ""; return; }
  const atoms = u.atoms || [];
  const chains = u.chains || [];
  const chips = [
    '<span class="chip accent"><b>' + esc(u.substrate_type || u.kind) + '</b></span>',
    '<span class="chip">原子 <b>' + (u.n_atoms ?? atoms.length) + '</b></span>',
    '<span class="chip">链 <b>' + esc(chains.map(c => c.chain + ":" + c.type).join(", ")) + '</b></span>',
  ];
  $("uploadSummary").innerHTML = chips.join("");
  const items = [];
  if (chains.some(ch => ch.type === "protein")) items.push(["蛋白", moleculeColors.protein]);
  if (u.kind === "ligand") items.push(["配体", moleculeColors.partner]);
  else if (chains.some(ch => ch.type !== "protein")) items.push(["核酸 / 配体", moleculeColors.partner]);
  $("viewerLegend").innerHTML = legendHtml(items);
}

function legendHtml(items) {
  return items.map(([name, color]) => '<span><i style="background:' + color + '"></i>' + esc(name) + '</span>').join("");
}

async function loadUploadViewer(u) {
  const view = state.uploadView;
  if (!view) return;
  view.clear();
  state.uploadModel = null;
  $("uploadStyle").hidden = true;
  $("viewerHint").style.display = "block";
  $("viewerHint").textContent = "正在加载结构…";
  try {
    const txt = await fetchStructure("/api/uploads/" + u.upload_id + "/structure?fmt=pdb");
    if (u !== state.upload) return;
    state.uploadModel = view.add(txt);
    const small = u.kind === "ligand";
    $("uploadStyle").value = small ? "ball" : "ribbon";
    $("uploadStyle").options[0].hidden = small;
    $("uploadStyle").hidden = false;
    applyUploadStyle(true);
    $("viewerHint").style.display = "none";
    if (state.hotspotIds.size) highlightHotspots();
  } catch (e) {
    if (u === state.upload) $("viewerHint").textContent = "结构加载失败";
  }
}

function applyUploadStyle(fit = false) {
  if (!state.uploadModel) return;
  const u = state.upload, small = u.kind === "ligand";
  const chains = (u.chains || []).filter(c => c.type !== "protein");
  styleStructure(state.uploadModel, {
    color: small ? moleculeColors.partner : moleculeColors.protein, chains, ligand:small
  }, $("uploadStyle").value);
  state.uploadView.render([state.uploadModel], fit);
}

function findUploadAtom(atom) {
  if (!state.upload || !atom) return null;
  const atoms = state.upload.atoms || [];
  const serial = Number(atom.serial);
  let rec = atoms.find(a => Number(a.serial) === serial);
  if (!rec && atom.index !== undefined) rec = atoms[Number(atom.index)];
  if (!rec && atom.resi !== undefined) {
    rec = atoms.find(a => String(a.chain) === String(atom.chain) && Number(a.resid) === Number(atom.resi) && a.atom_name === atom.name);
  }
  return rec || null;
}

function atomTypeLabel(rec) {
  const ch = (state.upload && state.upload.chains || []).find(c => c.chain === rec.chain);
  const t = ch ? ch.type : "";
  return t === "protein" ? "蛋白" : t === "dna" ? "DNA" : t === "rna" ? "RNA" : t === "ligand" ? "配体" : t;
}

function showAtomTooltip(atom, x, y) {
  const rec = findUploadAtom(atom);
  if (!rec) { hideAtomTooltip(); return; }
  const tip = $("atomTooltip");
  if (!tip) return;
  const selected = state.hotspotIds.has(Number(rec.serial));
  tip.innerHTML =
    '<b>' + esc(rec.resname + " " + rec.resid) + '</b> · ' + esc(rec.atom_name) +
    '<br><span class="muted">链 ' + esc(rec.chain) + '（' + esc(atomTypeLabel(rec)) + '） · 元素 ' + esc(rec.element) + ' · 序号 ' + esc(rec.serial) + '</span>' +
    '<br><span class="muted">坐标 (' + fmt(rec.x, 2) + ', ' + fmt(rec.y, 2) + ', ' + fmt(rec.z, 2) + ')</span>' +
    (selected ? '<br><span class="hot">★ 已选为热点原子</span>' : '');
  tip.classList.remove("hidden");
  positionTooltip(tip, x, y);
}

function hideAtomTooltip() {
  const tip = $("atomTooltip");
  if (tip) tip.classList.add("hidden");
}

function handleAtomClick(atom) {
  if (!state.picking || !state.upload) return;
  const rec = findUploadAtom(atom);
  if (!rec) return;
  const id = Number(rec.serial);
  if (state.hotspotIds.has(id)) state.hotspotIds.delete(id);
  else state.hotspotIds.add(id);
  renderHotspotPanel();
  highlightHotspots();
}

function highlightHotspots() {
  const v = state.viewer;
  if (!v) return;
  v.removeAllShapes();
  const atoms = (state.upload && state.upload.atoms) || [];
  for (const id of state.hotspotIds) {
    const a = atoms.find(x => Number(x.serial) === Number(id));
    if (!a) continue;
    v.addSphere({ center: { x: a.x, y: a.y, z: a.z }, radius: 0.55, color: "#fbbf24", opacity: 0.55 });
    v.addSphere({ center: { x: a.x, y: a.y, z: a.z }, radius: 0.22, color: "#fffbeb", opacity: 0.95 });
  }
  v.render();
}

function renderHotspotPanel() {
  const atoms = (state.upload && state.upload.atoms) || [];
  const ids = Array.from(state.hotspotIds);
  const chipHtml = ids.map(id => {
    const a = atoms.find(x => Number(x.serial) === Number(id));
    if (!a) return "";
    return '<span class="hot-chip">' + esc(a.chain + " / " + a.resname + " " + a.resid + " · " + a.atom_name) +
      '<button onclick="window.removeHotspot(' + id + ')">×</button></span>';
  }).join("");
  $("hotspotList").innerHTML = chipHtml;
  $("hotspotPanel").innerHTML = ids.length ? ids.map(id => {
    const a = atoms.find(x => Number(x.serial) === Number(id));
    if (!a) return "";
    return '<div class="hotspot-row"><span>' + esc(a.chain + " · " + a.resname + " " + a.resid + " · " + a.atom_name) +
      '</span><b>' + esc(a.element) + ' #' + id + '</b></div>';
  }).join("") : '<div class="muted small">尚未选择热点原子。请在结构中点击目标原子。</div>';
  const summary = $("designSummary");
  if (summary) {
    summary.innerHTML = state.upload
      ? '底物：<b>' + esc(state.upload.substrate_type) + '</b> · 热点原子：<b>' + ids.length + '</b> 个 · 生成链将使用 RFD4-Proteina 从头设计。'
      : '请先上传底物并选择热点。';
  }
}
window.removeHotspot = function(id) {
  state.hotspotIds.delete(Number(id));
  renderHotspotPanel();
  highlightHotspots();
};

function togglePicking(force) {
  state.picking = force === undefined ? !state.picking : force;
  $("btnTogglePicking").setAttribute("aria-pressed", state.picking);
  $("btnEnablePick2").textContent = state.picking ? "关闭原子点选" : "开启 / 关闭原子点选";
  $("viewer").classList.toggle("picking", state.picking);
  if (state.picking) showStep(2);
}

function toggleSpin() {
  if (!state.viewer) return;
  state.spinning = !state.spinning;
  state.uploadView.camera.spin(state.spinning);
  $("btnToggleSpin").setAttribute("aria-pressed", state.spinning);
  $("btnToggleSpin").querySelector("span").textContent = state.spinning ? "停止旋转" : "自动旋转";
}

// ---------------- design job ----------------
async function startDesign() {
  if (!state.upload) { alert("请先上传底物"); return; }
  if (state.hotspotIds.size === 0) { alert("请至少选择一个热点原子"); showStep(2); return; }
  const payload = {
    upload_id: state.upload.upload_id,
    hotspot_ids: Array.from(state.hotspotIds).map(Number),
    length_min: Number($("lengthMin").value),
    length_max: Number($("lengthMax").value),
    num_designs: Number($("numDesigns").value),
    seed: Number($("seedInput").value),
  };
  if (!$("lengthMin").reportValidity() || !$("lengthMax").reportValidity()) return;
  if (payload.length_max < payload.length_min) { alert("最大值不能小于最小值"); return; }
  if (payload.length_max - payload.length_min > 200) { alert("最大与最小氨基酸数之差不能超过 200"); return; }
  $("btnStartDesign").disabled = true;
  const token = ++actionToken;
  try {
    const r = await fetch("/api/design", { method: "POST", headers: {"Content-Type":"application/json"}, body: JSON.stringify(payload) });
    const j = await r.json();
    if (token !== actionToken) return;
    if (!r.ok) throw new Error(j.detail || "提交失败");
    clearPreviousResults({keepHotspots:true});
    state.job = j.job;
    showStep(4);
    updateJobUI(j.job);
    loadHistory();
    pollTask("job");
  } catch (e) {
    if (token === actionToken) alert("提交失败：" + e.message);
  } finally {
    $("btnStartDesign").disabled = false;
  }
}

function isActive(task) {
  return task.status === "queued" || task.status === "running";
}

function renderProgress(kind, task, label) {
  const active = isActive(task);
  const phase = $(kind + "Phase");
  const card = phase.closest(".progress-card");
  card.classList.toggle("running", active);
  card.classList.remove("retrying");
  if (phase.textContent !== label) phase.textContent = label;
  const terminal = ["completed", "partial", "failed", "interrupted"].includes(task.status);
  const pct = terminal ? 100 : Math.max(0, Math.min(99.9, task.progress || 0));
  $(kind + "Pct").textContent = pct + "%";
  const fill = $(kind + "ProgressFill");
  fill.style.width = pct + "%";
  fill.parentElement.setAttribute("aria-valuenow", pct);
  const seconds = task.elapsed_seconds;
  const elapsed = Number.isFinite(seconds)
    ? (task.status === "queued" ? "已等待 " : "已运行 ") + Math.floor(seconds/60) + " 分 " + seconds%60 + " 秒 · "
    : "";
  $(kind + "Sync").textContent = active ? elapsed + "最近同步 " + new Date().toTimeString().slice(0, 8) : "";
}

// Only one outstanding request per task. Ignore stale replies after switching jobs.
async function pollTask(kind) {
  const current = state[kind];
  if (!current || !isActive(current)) return;
  const url = kind === "job" ? "/api/jobs/" : "/api/dockings/";
  let next;
  try {
    const response = await fetch(url + current.id, {signal: AbortSignal.timeout(10000)});
    if (!response.ok) {
      const err = new Error("请求失败");
      err.status = response.status;
      throw err;
    }
    next = await response.json();
    if (!next || next.id !== current.id) {
      const err = new Error("任务不匹配");
      err.permanent = true;
      throw err;
    }
  } catch (e) {
    if (state[kind] !== current) return;
    const status = e && e.status;
    if ((e && e.permanent) || (status >= 400 && status < 500 && status !== 408 && status !== 429)) {
      $(kind + "Sync").textContent = "无法继续同步（" + (status || "任务不匹配") + "），请刷新页面或重新选择任务";
      $(kind + "Phase").closest(".progress-card").classList.remove("retrying", "running");
      return;
    }
    $(kind + "Sync").textContent = "进度同步中断，正在重试…";
    $(kind + "Phase").closest(".progress-card").classList.add("retrying");
    state[kind + "Timer"] = setTimeout(() => pollTask(kind), 3000);
    return;
  }
  if (state[kind] !== current) return;
  state[kind] = next;
  if (kind === "job") updateJobUI(next);
  else updateDockUI(next);
  if (isActive(next)) {
    state[kind + "Timer"] = setTimeout(() => pollTask(kind), 1500);
  } else {
    if (kind === "dock") renderDockResults();
    else if (next.results && next.results.length) {
      renderResults();
      loadDockings();
    }
    loadHistory();
  }
}

function updateJobUI(j) {
  renderProgress("job", j, phaseLabel(j.phase || j.status));
  $("btnToResults").classList.toggle("hidden", !["completed", "partial"].includes(j.status));
  $("jobMessage").textContent = j.message || "";
  $("jobEta").textContent = j.status === "running" ? fmtEta(j.eta_seconds) : "";
  const timings = j.timings || {};
  $("jobMeta").innerHTML =
    '任务 ID：<b>' + esc(j.id) + '</b><br>' +
    '生成条数：<b>' + (j.params ? j.params.num_designs : "—") + '</b> · 长度区间：<b>' +
    (j.params ? j.params.length_min + "–" + j.params.length_max : "—") + '</b><br>' +
    (timings.design_seconds ? '生成耗时：<b>' + timings.design_seconds + ' s</b><br>' : '') +
    (timings.refold_seconds ? '复折叠耗时：<b>' + timings.refold_seconds + ' s</b><br>' : '') +
    (j.error ? '<span style="color:#fb7185">' + esc(j.error) + '</span>' : '') +
    (j.refold_error ? '<span style="color:#fbbf24">复折叠提示：' + esc(j.refold_error.slice(-300)) + '</span>' : '');
}
function phaseLabel(p) {
  return ({queued:"排队中", generating:"RFD4 生成中", refolding:"OpenFold3 复折叠中", evaluating:"汇总指标中", completed:"已完成", partial:"部分完成", failed:"失败", interrupted:"已中断"})[p] || p || "—";
}

// ---------------- results ----------------
function metricClass(key, val) {
  if (val === null || val === undefined || Number.isNaN(Number(val))) return "";
  if (key === "unknown_residues") return val === 0 ? "good" : "bad";
  if (key === "ca_step_outliers") return val === 0 ? "good" : "warn";
  if (key === "bsa") return val >= 600 ? "good" : val >= 300 ? "warn" : "";
  if (key === "rmsd" || key === "binder_rmsd") return val <= 2 ? "good" : val <= 5 ? "warn" : "bad";
  if (key === "plddt") return val >= 80 ? "good" : val >= 60 ? "warn" : "bad";
  if (key === "iptm") return val >= 60 ? "good" : val >= 35 ? "warn" : "";
  if (key === "hotspot_min_distance") return val <= 4.5 ? "good" : "warn";
  return "";
}

function sortedResults() {
  const list = (state.job && state.job.results) ? [...state.job.results] : [];
  const key = state.sort;
  list.sort((a, b) => {
    const ma = a.metrics || {}, mb = b.metrics || {};
    let va, vb;
    if (key === "screen_score") { va = a.screen_score ?? 1e9; vb = b.screen_score ?? 1e9; return va - vb; }
    va = ma[key]; vb = mb[key];
    if (va === null || va === undefined) return 1;
    if (vb === null || vb === undefined) return -1;
    if (key === "bsa" || key === "plddt" || key === "iptm") return vb - va;
    return va - vb;
  });
  return list;
}

function renderResults() {
  if (!state.job) return;
  const list = sortedResults();
  if (!list.length) { $("resultList").innerHTML = '<div class="muted small">暂无结果</div>'; return; }
  $("resultList").innerHTML = list.map(r => {
    const m = r.metrics || {};
    const checked = state.selectedResults.has(r.id) ? "checked" : "";
    const metrics = [
      ["未知残基", "unknown_residues", m.unknown_residues, 0],
      ["CA 步长均值 (Å)", "ca_step_mean", m.ca_step_mean, 2],
      ["CA 异常数", "ca_step_outliers", m.ca_step_outliers, 0],
      ["界面 BSA (Å²)", "bsa", m.bsa, 1],
      ["普通 RMSD (Å)", "rmsd", m.rmsd, 2],
      ["Binder RMSD (Å)", "binder_rmsd", m.binder_rmsd, 2],
      ["pLDDT", "plddt", m.plddt, 1],
      ["ipTM", "iptm", m.iptm, 2],
      ["min iPAE (Å)", "min_ipae", m.min_ipae, 2],
      ["热点最近距离 (Å)", "hotspot_min_distance", m.hotspot_min_distance, 2],
      ["热点接触残基", "hotspot_contact_residues", m.hotspot_contact_residues, 0],
      ["综合分", "screen_score", r.screen_score, 2],
    ];
    const metricsHtml = metrics.map(([label, key, val, dig]) =>
      '<div class="metric ' + metricClass(key, val) + '"><small>' + label + '</small><b>' +
      (typeof val === "number" ? fmt(val, dig) : "—") + '</b></div>'
    ).join("");
    return '<div class="result-card" data-id="' + r.id + '">' +
      '<div class="result-head"><div class="result-title"><input type="checkbox" ' + checked +
      ' onchange="window.toggleResultSelection(\'' + r.id + '\', this.checked)">' + esc(r.id) +
      ' <span class="chip">长度 ' + (r.length ?? "—") + '</span><span class="chip">复折叠：' +
      esc(r.refold_status === "done" ? "完成" : r.refold_status === "failed" ? "失败" : r.refold_status || "待定") + '</span></div>' +
      '<span class="muted small">' + esc((r.sequence || "").slice(0, 24)) + ((r.sequence || "").length > 24 ? "…" : "") + '</span></div>' +
      '<div class="metric-grid">' + metricsHtml + '</div>' +
      '<div class="result-actions">' +
      '<button class="btn tiny" onclick="window.openResultModal(\'' + r.id + '\',\'design\')">查看设计结构</button>' +
      (r.refolded_pdb ? '<button class="btn tiny" onclick="window.openResultModal(\'' + r.id + '\',\'refold\')">查看复折叠结构</button>' : '') +
      (r.refolded_pdb ? '<button class="btn tiny" onclick="window.openResultModal(\'' + r.id + '\',\'overlay\')">叠加对比</button>' : '') +
      '</div></div>';
  }).join("");
  renderDockSelected();
}

window.toggleResultSelection = function(id, checked) {
  if (checked && state.selectedResults.size < MAX_DOCK_RESULTS) state.selectedResults.add(id);
  if (!checked) state.selectedResults.delete(id);
  renderDockSelected();
};
window.openResultModal = function(id, mode) {
  const r = (state.job.results || []).find(x => x.id === id);
  if (!r) return;
  openStructureModal(r, mode);
};

function renderDockSelected() {
  const ids = Array.from(state.selectedResults);
  $("selectionCount").textContent = `已选择 ${ids.length} / ${MAX_DOCK_RESULTS} 个候选蛋白` +
    (ids.length >= MAX_DOCK_RESULTS ? "，取消勾选后可更换" : "");
  $("resultList").querySelectorAll('input[type="checkbox"]').forEach(box => {
    box.disabled = !box.checked && ids.length >= MAX_DOCK_RESULTS;
  });
  $("dockSelected").innerHTML = ids.length
    ? ids.map(id => '<span class="hot-chip" style="border-color:rgba(94,234,212,.35);background:rgba(94,234,212,.08);color:#a7f3e8">' + esc(id) + '</span>').join("")
    : '<span class="muted small">尚未选择候选蛋白，请返回上一步勾选。</span>';
}

// ---------------- docking ----------------
async function loadDockings() {
  if (!state.job) return;
  try {
    const jobId = state.job.id;
    const r = await fetch("/api/jobs/" + jobId + "/dockings");
    const j = await r.json();
    if (state.job?.id !== jobId) return;
    state.dockings = j.dockings || [];
    for (const d of state.dockings) {
      if (state.job?.id !== jobId) return;
      if (["completed", "partial", "failed"].includes(d.status) && !state.dockDetails[d.id]) {
        try {
          const rr = await fetch("/api/dockings/" + d.id);
          if (rr.ok) state.dockDetails[d.id] = await rr.json();
        } catch (e) {}
      }
    }
    if (state.job?.id !== jobId) return;
    const active = state.dockings.find(isActive);
    if (!state.dock && active) {
      state.dock = active;
      updateDockUI(active);
      pollTask("dock");
    }
    renderDockResults();
  } catch (e) {}
}

async function startDocking() {
  if (!state.job) return;
  if (state.selectedResults.size === 0) { alert("请先选择至少一个候选蛋白"); return; }
  if (state.selectedResults.size > MAX_DOCK_RESULTS) { alert("每批最多选择 20 个候选蛋白"); return; }
  const jobId = state.job.id;
  const token = ++actionToken;
  const fd = new FormData();
  fd.append("result_ids", JSON.stringify(Array.from(state.selectedResults)));
  fd.append("exhaustiveness", $("exhaustiveness").value || "8");
  const f = $("dockFile").files[0];
  const smi = $("dockSmiles").value.trim();
  if (f) fd.append("file", f);
  else if (smi) fd.append("smiles", smi);
  else if (state.upload) fd.append("upload_id", state.upload.upload_id);
  $("btnStartDock").disabled = true;
  try {
    const r = await fetch("/api/jobs/" + state.job.id + "/dock", { method: "POST", body: fd });
    const j = await r.json();
    if (token !== actionToken || state.job?.id !== jobId) return;
    if (!r.ok) throw new Error(j.detail || "提交失败");
    clearTimeout(state.dockTimer);
    state.dock = j;
    updateDockUI(j);
    pollTask("dock");
  } catch (e) {
    if (token === actionToken) alert("对接提交失败：" + e.message);
  } finally {
    $("btnStartDock").disabled = false;
  }
}

function updateDockUI(d) {
  $("dockProgressCard").style.display = "block";
  const engine = d.engine === "nucleic_acid" ? "LightDock" : "AutoDock Vina";
  const phases = {queued:"排队中", running:engine + " 对接中", completed:"对接完成", partial:"部分完成", failed:"对接失败", interrupted:"已中断"};
  renderProgress("dock", d, phases[d.status] || "等待中");
  $("dockMessage").textContent = d.error || d.message || "";
}

function renderDockResults() {
  const cards = [];
  if (state.dock && state.dock.results && state.dock.results.length) {
    cards.push('<div class="muted small">当前对接任务：' + esc(state.dock.id) + '</div>');
    cards.push(...state.dock.results.map(r => renderDockCard(state.dock.id, r)));
  }
  const seen = new Set(state.dock ? [state.dock.id] : []);
  for (const d of state.dockings || []) {
    if (seen.has(d.id)) continue;
    cards.push('<div class="muted small" style="margin-top:8px">历史对接：' + esc(d.id) + ' · 配体：' + esc(d.ligand_filename || "—") + '</div>');
    const detail = state.dockDetails[d.id];
    if (detail && detail.results && detail.results.length) {
      cards.push(...detail.results.map(r => renderDockCard(d.id, r)));
    } else {
      cards.push('<div class="dock-card">状态：' + esc(d.status) + ' · 结果数：' + d.n_results + '</div>');
    }
  }
  $("dockResults").innerHTML = cards.join("") || '<div class="muted small">暂无对接结果</div>';
}

function renderDockCard(dockId, r) {
  if (r.status === "failed") {
    return '<div class="dock-card"><h4>' + esc(r.result_id) + '</h4><span style="color:#fb7185">对接失败：' + esc(r.error || "") + '</span></div>';
  }
  const modes = r.modes || [];
  const unit = r.score_unit || "kcal/mol";
  const engineLabel = r.engine === "LightDock" ? "LightDock · pyDockDNA" : "AutoDock Vina";
  return '<div class="dock-card"><h4>' + esc(r.result_id) + ' <span class="aff">' + fmt(r.best_affinity, 2) + ' ' + esc(unit) + '</span> <span class="chip">' + engineLabel + '</span></h4>' +
    '<div>构象数：' + (r.n_modes ?? modes.length) + ' · 接触残基数：' + (modes[0] ? (modes[0].n_contact_residues ?? "—") : "—") +
    ' · 热点命中率：' + (modes[0] && modes[0].hotspot_hit_fraction != null ? fmt(modes[0].hotspot_hit_fraction * 100, 1) + "%" : "—") +
    ' · 热点最近距离：' + (modes[0] && modes[0].hotspot_min_distance != null ? fmt(modes[0].hotspot_min_distance, 2) + " Å" : "—") + '</div>' +
    '<div class="muted small" style="margin-top:4px">' + (unit === "kcal/mol" ? "结合能列表：" : "评分列表：") + modes.slice(0, 5).map(m => fmt(m.affinity, 2)).join(" / ") + '</div>' +
    '<div class="result-actions"><button class="btn tiny" onclick="window.openDockModal(\'' + dockId + '\',\'' + r.result_id + '\',0)">查看对接构象</button>' +
    '<a class="btn tiny" href="/api/dockings/' + dockId + '/structure/' + r.result_id + '/log" target="_blank">对接日志</a></div></div>';
}

// ---------------- history ----------------
async function loadHistory() {
  try {
    const r = await fetch("/api/jobs");
    const j = await r.json();
    const sel = $("historySelect");
    sel.innerHTML = '<option value="">历史任务</option>' + (j.jobs || []).map(x =>
      '<option value="' + x.id + '">' + x.id.slice(-13) + ' · ' + esc(x.substrate?.filename || "—") + ' · ' + x.status + '</option>'
    ).join("");
  } catch (e) {}
}
let historyRequest;
async function loadJobIntoView(jobId) {
  actionToken++;
  historyRequest?.abort();
  historyRequest = new AbortController();
  const {signal} = historyRequest;
  try {
    const r = await fetch("/api/jobs/" + jobId, {signal});
    if (!r.ok) return;
    const job = await r.json();
    if (signal.aborted) return;
    clearPreviousResults();
    state.job = job;
    updateJobUI(job);
    const done = ["completed", "partial"].includes(job.status);
    showStep(done ? 5 : 4);
    if (done) renderResults();
    else if (isActive(job)) pollTask("job");

    // The history API omits atom details. Restore the matching structure
    // instead of leaving a different upload (or the illustration) on screen.
    const u = job.substrate;
    if (u?.upload_id) {
      const savedHotspots = job.params?.hotspot_ids ?? job.params?.hotspot_atom_ids ?? [];
      state.hotspotIds = new Set(savedHotspots.map(Number).filter(Number.isFinite));
      if (job.params) {
        if (job.params.length_min != null) $("lengthMin").value = job.params.length_min;
        if (job.params.length_max != null) $("lengthMax").value = job.params.length_max;
        if (job.params.num_designs != null) $("numDesigns").value = job.params.num_designs;
        if (job.params.seed != null) $("seedInput").value = job.params.seed;
      }
      const loading = displayUpload(u);
      const info = await fetch("/api/uploads/" + u.upload_id, {signal});
      if (info.ok) {
        const full = await info.json();
        if (state.upload !== u || signal.aborted) return;
        u.atoms = full.atoms;
        renderUploadSummary();
        renderHotspotPanel();
        if (state.uploadModel && state.hotspotIds.size) highlightHotspots();
      }
      await loading;
    }
    if (state.job === job) await loadDockings();
  } catch (e) {
    if (e.name !== "AbortError") console.warn("历史结构加载失败", e);
  }
}

// ---------------- events ----------------
function bindEvents() {
  document.querySelectorAll(".step").forEach(el => el.addEventListener("click", () => showStep(Number(el.dataset.step))));
  $("fileInput").addEventListener("change", (e) => { if (e.target.files[0]) uploadFile(e.target.files[0]); });
  const dz = $("dropzone");
  dz.addEventListener("dragover", e => { e.preventDefault(); dz.classList.add("drag"); });
  dz.addEventListener("dragleave", () => dz.classList.remove("drag"));
  dz.addEventListener("drop", e => { e.preventDefault(); dz.classList.remove("drag"); if (e.dataTransfer.files[0]) uploadFile(e.dataTransfer.files[0]); });
  $("btnUploadSmiles").addEventListener("click", uploadSmiles);
  $("smilesInput").addEventListener("keydown", e => { if (e.key === "Enter") uploadSmiles(); });
  $("uploadStyle").addEventListener("change", () => applyUploadStyle());
  $("btnResetView").addEventListener("click", () => {
    if (state.spinning) toggleSpin();
    state.uploadView?.reset();
  });
  $("btnToggleSpin").addEventListener("click", toggleSpin);
  $("btnTogglePicking").addEventListener("click", () => togglePicking());
  $("btnEnablePick2").addEventListener("click", () => togglePicking());
  $("btnToStep2").addEventListener("click", () => { showStep(2); });
  $("btnBackTo1").addEventListener("click", () => showStep(1));
  $("btnToStep3").addEventListener("click", () => { if (state.hotspotIds.size === 0) { alert("请先选择热点原子"); return; } renderHotspotPanel(); showStep(3); });
  $("btnBackTo2").addEventListener("click", () => showStep(2));
  $("btnStartDesign").addEventListener("click", startDesign);
  $("btnToResults").addEventListener("click", () => { renderResults(); showStep(5); });
  $("btnToDocking").addEventListener("click", () => {
    if (state.selectedResults.size === 0) { alert("请勾选至少一个候选蛋白"); return; }
    renderDockSelected(); showStep(6); loadDockings(); renderDockResults();
  });
  $("btnDownloadJob").addEventListener("click", () => { if (state.job) window.location.href = "/api/jobs/" + state.job.id + "/download"; });
  $("btnSelectTop").addEventListener("click", () => {
    const list = sortedResults().slice(0, 3);
    state.selectedResults = new Set(list.map(r => r.id));
    renderResults();
  });
  $("resultSort").addEventListener("change", (e) => { state.sort = e.target.value; renderResults(); });
  $("btnStartDock").addEventListener("click", startDocking);
  $("historySelect").addEventListener("change", (e) => { if (e.target.value) loadJobIntoView(e.target.value); });
  bindModalEvents();
}

window.addEventListener("DOMContentLoaded", () => {
  initViewers();
  bindEvents();
  checkHealth();
  loadHistory();
  renderHotspotPanel();
});
