function renderModalSideMetrics(r) {
  const m = r.metrics || {};
  const rows = [
    ["未知残基", m.unknown_residues], ["CA 步长均值 (Å)", fmt(m.ca_step_mean, 2)],
    ["CA 步长异常数", m.ca_step_outliers], ["界面 BSA (Å²)", fmt(m.bsa, 1)],
    ["普通 RMSD (Å)", fmt(m.rmsd, 2)], ["Binder RMSD (Å)", fmt(m.binder_rmsd, 2)],
    ["pLDDT", fmt(m.plddt, 1)], ["ipTM", fmt(m.iptm, 2)], ["min iPAE (Å)", fmt(m.min_ipae, 2)],
    ["热点最近距离 (Å)", fmt(m.hotspot_min_distance, 2)], ["热点接触残基", m.hotspot_contact_residues],
    ["综合分", fmt(r.screen_score, 2)],
  ];
  return '<h4>评价指标</h4>' + rows.map(([k, v]) =>
    '<div class="detail-row"><span>' + k + '</span><b>' + esc(v ?? "—") + '</b></div>'
  ).join("") +
  '<h4>序列</h4><code>' + esc(r.sequence || "—") + '</code>' +
  '<h4>下载</h4>' +
  '<div style="display:flex;gap:5px;flex-wrap:wrap"><a class="btn tiny" href="/api/jobs/' + state.job.id + '/structure/' + r.id + '/cif">设计 CIF</a>' +
  '<a class="btn tiny" href="/api/jobs/' + state.job.id + '/structure/' + r.id + '/pdb">设计 PDB</a>' +
  (r.refolded_cif ? '<a class="btn tiny" href="/api/jobs/' + state.job.id + '/structure/' + r.id + '/refold_cif">复折叠 CIF</a>' : '') + '</div>';
}

const layerButtons = {design:"modalToggleDesign", refold:"modalToggleRefold", pose:"modalTogglePoses"};

function beginScene(title, docking, hasRefold = false) {
  state.scene?.controller.abort();
  const scene = state.scene = {
    controller: new AbortController(), layers: {}, selected: null, highlight: true, docking
  };
  $("modalTitle").textContent = title;
  $("modalSubtitle").textContent = "";
  $("modalLegend").replaceChildren();
  $("modalSide").replaceChildren();
  $("modalSide").scrollTop = 0;
  $("modalStyle").value = "ribbon";
  setModalSpin(false);
  $("modelMessage").textContent = "正在加载结构…";
  $("clearSelection").hidden = true;
  $("modalToggleDesign").hidden = docking;
  $("modalToggleRefold").hidden = docking || !hasRefold;
  $("modalTogglePoses").hidden = !docking;
  for (const id of Object.values(layerButtons)) {
    $(id).disabled = true;
    $(id).setAttribute("aria-pressed", "false");
  }
  state.uploadView?.camera.spin(false);
  const dialog = $("structureModal");
  if (!dialog.open) dialog.showModal();
  if (!state.modalView) {
    state.modalView = createStructureView($("modalViewer"), {
      onAtom: inspectResultAtom,
      onLeave: () => $("modalTooltip").classList.add("hidden"),
      reset: resetModalView
    });
    state.modalViewer = state.modalView.viewer;
  }
  state.modalViewer.resize();
  state.modalView.clear();
  return scene;
}

function showStructureError(error) {
  if (error.name === "AbortError") return;
  $("modelMessage").textContent = state.modalView ? "无法显示结构，请检查文件后重试" : "无法启动 3D 视图，请检查 WebGL 支持";
  console.error(error);
}

async function openStructureModal(result, mode) {
  try {
    const scene = beginScene("候选蛋白 · " + result.id, false, !!result.refolded_pdb);
    const url = "/api/jobs/" + state.job.id + "/structure/" + result.id + "/";
    const chains = state.job.substrate?.chains || [];
    $("modalSubtitle").textContent = (result.length ?? "—") + " aa";
    $("modalSide").innerHTML = '<div id="contacts"></div>' + renderModalSideMetrics(result);
    const files = [
      ["design", "pdb", "设计", moleculeColors.protein, mode !== "refold"],
      ["refold", "refold_pdb", "复折叠", moleculeColors.refold, mode !== "design"]
    ];
    if (!result.refolded_pdb) files.pop();
    const results = await Promise.allSettled(files.map(([,file]) =>
      fetchStructure(url + file, scene.controller.signal)));
    if (scene !== state.scene) return;
    for (const [i, {value}] of results.entries()) {
      if (!value) continue;
      const [key,,label,color,visible] = files[i];
      scene.layers[key] = {model:state.modalView.add(value), label, color, chains, visible};
    }
    if (!Object.values(scene.layers).some(layer => layer.visible)) throw new Error("结构文件不可用");
    if (results.some(r => r.status === "rejected")) $("modalSubtitle").textContent += " · 部分结构不可用";
    scene.contacts = result.metrics?.hotspot_contacts || [];
    scene.contactCount = result.metrics?.hotspot_contact_residues;
    scene.contactChain = result.design_chain;
    displayContacts();
    renderScene(true);
  } catch (e) { showStructureError(e); }
}

async function openDockModal(dockId, resultId, modeIdx = 0) {
  try {
    const scene = beginScene("对接构象 · " + resultId, true);
    const base = "/api/dockings/" + dockId;
    const url = base + "/structure/" + resultId + "/";
    const {signal} = scene.controller;
    const [detail, receptor, poses] = await Promise.all([
      state.dockDetails[dockId] || fetch(base,{signal}).then(response => response.json()),
      fetchStructure(url + "receptor", signal), fetchStructure(url + "poses", signal)
    ]);
    if (scene !== state.scene) return;
    scene.result = detail.results?.find(r => r.result_id === resultId);
    if (!scene.result) throw new Error("没有对接结果");
    scene.poses = poses.split(/^MODEL\s+\d+.*$/m)
      .map(part => part.split(/^ENDMDL/m)[0]).filter(part => /^(ATOM  |HETATM)/m.test(part));
    scene.layers.receptor = {
      model:state.modalView.add(receptor), label:"受体", color:moleculeColors.protein, visible:true
    };
    const modes = scene.result.modes || [];
    $("modalSide").innerHTML =
      '<div id="contacts"></div><h4>构象</h4><div id="modeButtons">' +
      modes.map((m, i) => '<button class="btn tiny" data-mode="' + i + '"' +
        (scene.poses[i] ? '' : ' disabled') + '>#' + (i+1) + ' · ' + fmt(m.affinity) + '</button>').join("") +
      '</div><h4>对接评分</h4><div id="modeSummary"></div>' +
      '<h4>下载</h4><a class="btn tiny" href="' + base + '/download">下载对接结果包</a>';
    showPose(modeIdx, true);
  } catch (e) { showStructureError(e); }
}

function showPose(i, fit = false) {
  const scene = state.scene;
  const res = scene.result;
  const mode = res.modes?.[i] || {};
  if (!scene.poses[i]) throw new Error("没有对应构象");
  // Keep the receptor, the camera and the dialog. Only replace the pose model.
  if (scene.layers.pose) state.modalViewer.removeModel(scene.layers.pose.model);
  scene.layers.pose = {
    model:state.modalView.add(scene.poses[i]), label:"配体", color:moleculeColors.partner,
    ligand:true, visible:true
  };
  scene.selected = null;
  scene.contacts = mode.contacts || [];
  const unit = res.score_unit || "kcal/mol";
  const score = (unit === "kcal/mol" ? "结合能 " : "对接评分 ") + fmt(mode.affinity) + " " + unit;
  $("modalSubtitle").textContent = "构象 " + (i+1) + " / " + scene.poses.length + " · " + score;
  $("modeSummary").innerHTML = '<div>' + esc(score) + '</div><div>热点命中率：<b>' +
    (mode.hotspot_hit_fraction != null ? fmt(mode.hotspot_hit_fraction*100,1) + "%" : "—") +
    '</b></div><div>热点最近距离：<b>' + (mode.hotspot_min_distance != null ? fmt(mode.hotspot_min_distance) + " Å" : "—") + '</b></div>';
  $("modeButtons").querySelectorAll("button").forEach(btn => {
    btn.setAttribute("aria-pressed", Number(btn.dataset.mode) === i);
  });
  displayContacts();
  renderScene(fit);
}

function residueName(a) {
  return [a.chain, a.resn, a.resi + (a.icode?.trim() || "")].filter(Boolean).join(" ");
}

function residueKey(a) {
  return [a.chain, a.resn, a.resi, a.icode].join("/");
}

// Match annotations to atoms in the corresponding model, never to a ligand
// or a different chain with the same residue number. Counts alone have no IDs.
function displayContacts() {
  const scene = state.scene;
  const contacts = scene.contacts;
  const panel = $("contacts");
  const layers = scene.docking ? [scene.layers.receptor] : Object.values(scene.layers);
  for (const layer of layers) {
    layer.contacts = contacts.map(c => {
      const chain = c.chain ?? scene.contactChain;
      const sel = {resi:Number(c.resid), resn:c.resname};
      if (chain != null) sel.chain = chain;
      if (c.icode != null) sel.icode = c.icode;
      const atoms = layer.model.selectedAtoms(sel);
      if (new Set(atoms.map(residueKey)).size !== 1) return null;
      return atoms[0];
    });
    layer.contactKeys = new Set(layer.contacts.filter(Boolean).map(residueKey));
  }
  const title = scene.docking ? "接触残基" : "设计热点接触残基";
  if (!contacts.length) {
    const count = scene.contactCount;
    panel.innerHTML = '<h4>' + title + '</h4><div class="muted">' +
      (count ? '历史记录仅保存数量（' + count + ' 个），可在模型中点选残基。' : count === 0 ? '0 个' : '暂无接触标注') + '</div>';
    return;
  }
  panel.innerHTML = '<div class="contact-head"><h4>' + title + ' · ' + contacts.length +
    '</h4><button id="toggleContacts" aria-pressed="' + scene.highlight +
    '" class="btn tiny">高亮<span class="switch"></span></button></div>' +
    '<div class="contact-list">' + contacts.map((c,i) => {
      const atom = layers.find(l => l.contacts[i])?.contacts[i];
      return '<button data-contact="' + i + '" title="定位残基"><span>' +
        esc(atom ? residueName(atom) : c.resname + " " + c.resid) + '</span>' +
        (c.min_dist != null ? '<small>' + fmt(c.min_dist) + ' Å</small>' : '') + '</button>';
    }).join("") + '</div>';
}

function markResidues(model, matches, color, selected = false) {
  const emphasis = ballAndStick(color, selected ? 1.15 : .86);
  if (selected) {
    emphasis.stick.colorfunc = emphasis.sphere.colorfunc = () => color;
  }
  model.setStyle({predicate:matches}, emphasis, true);
  model.setStyle({predicate:a => a.style.cartoon && matches(a)}, {cartoon:{color}}, true);
}

function renderScene(fit = false, restyle = true) {
  const scene = state.scene;
  const layers = Object.values(scene.layers);
  const visible = layers.filter(layer => layer.visible);
  const legend = [];
  for (const [name,layer] of Object.entries(scene.layers)) {
    const {model, color, label} = layer;
    if (restyle) {
      styleStructure(model, layer, $("modalStyle").value);
      if (scene.highlight && layer.contactKeys?.size) {
        markResidues(model, a => layer.contactKeys.has(residueKey(a)), moleculeColors.contact);
      }
      if (scene.selected?.model === model.getID()) {
        const key = residueKey(scene.selected);
        markResidues(model, a => residueKey(a) === key, moleculeColors.selected, true);
      }
    }
    if (layer.visible) {
      model.show();
      legend.push([label, color]);
    } else model.hide();
    if (layerButtons[name]) {
      const btn = $(layerButtons[name]);
      btn.setAttribute("aria-pressed", layer.visible);
      btn.disabled = !scene.docking && layers.length === 1;
    }
  }
  if (!scene.docking && visible.some(l => l.chains?.length)) legend.push(["底物",moleculeColors.partner]);
  if (scene.highlight && visible.some(l => l.contactKeys?.size)) legend.push([scene.docking ? "接触残基" : "设计接触标注",moleculeColors.contact]);
  $("modalLegend").innerHTML = legendHtml(legend);
  $("clearSelection").hidden = !scene.selected;
  if (scene.selected) $("clearSelection").textContent = residueName(scene.selected) + "  ×";
  $("contacts").querySelectorAll("[data-contact]").forEach(btn => {
    const atom = visible.find(l => l.contacts?.[btn.dataset.contact])?.contacts[btn.dataset.contact];
    btn.disabled = !atom;
    btn.setAttribute("aria-pressed", visible.some(l => {
      const a = l.contacts?.[btn.dataset.contact];
      return a && scene.selected?.model === a.model && residueKey(scene.selected) === residueKey(a);
    }));
  });
  state.modalView.render(visible.map(l => l.model), fit);
  $("modelMessage").textContent = "";
}

function chooseResidue(atom, focus = false) {
  const scene = state.scene;
  if (!scene) return;
  scene.selected = atom;
  renderScene();
  if (focus) {
    setModalSpin(false);
    const key = residueKey(atom);
    state.modalViewer.zoomTo({model:atom.model, predicate:a => residueKey(a) === key});
  }
}

function inspectResultAtom(atom, click, x, y) {
  const scene = state.scene;
  if (!scene) return;
  if (click) {
    const selected = scene.selected;
    chooseResidue(selected?.model === atom.model && residueKey(selected) === residueKey(atom) ? null : atom);
    return;
  }
  const layer = Object.values(scene.layers).find(l => l.model.getID() === atom.model);
  const tip = $("modalTooltip");
  tip.textContent = layer.label + " · " + residueName(atom) + " · " + atom.atom +
    (layer.contactKeys?.has(residueKey(atom)) ? " · 接触残基" : "");
  tip.classList.remove("hidden");
  positionTooltip(tip, x, y);
}

function setModalSpin(active) {
  const button = $("modalSpin");
  button.setAttribute("aria-pressed", active);
  button.title = active ? "停止旋转" : "自动旋转";
  button.setAttribute("aria-label", button.title);
  state.modalView?.camera.spin(active);
}

function resetModalView() {
  setModalSpin(false);
  if (state.scene?.selected) chooseResidue(null);
  state.modalView?.reset();
}

function bindModalEvents() {
  $("modalClose").addEventListener("click", () => $("structureModal").close());
  $("structureModal").addEventListener("close", () => {
    if ($("structureModal").open) return;
    state.scene?.controller.abort();
    state.scene = null;
    setModalSpin(false);
    state.modalView?.camera.stop();
    state.uploadView?.camera.spin(state.spinning);
  });
  $("modalReset").addEventListener("click", resetModalView);
  $("modalSpin").addEventListener("click", () => {
    setModalSpin($("modalSpin").getAttribute("aria-pressed") !== "true");
  });
  $("modalStyle").addEventListener("change", () => {
    if (state.scene && Object.keys(state.scene.layers).length) renderScene();
  });
  $("clearSelection").addEventListener("click", () => chooseResidue(null));
  $("modalSide").addEventListener("click", e => {
    const btn = e.target.closest("button");
    const scene = state.scene;
    if (!btn || !scene) return;
    if (btn.id === "toggleContacts") {
      scene.highlight = !scene.highlight;
      btn.setAttribute("aria-pressed", scene.highlight);
      renderScene();
    } else if (btn.hasAttribute("data-contact")) {
      const idx = btn.dataset.contact;
      const layer = Object.values(scene.layers).find(l => l.visible && l.contacts?.[idx]);
      if (layer) chooseResidue(layer.contacts[idx], true);
    } else if (btn.hasAttribute("data-mode") && btn.getAttribute("aria-pressed") !== "true") {
      try { showPose(Number(btn.dataset.mode)); } catch (error) { showStructureError(error); }
    }
  });
  for (const [key, id] of Object.entries(layerButtons)) {
    $(id).addEventListener("click", () => {
      const scene = state.scene;
      const layer = scene?.layers[key];
      if (!layer) return;
      layer.visible = !layer.visible;
      if (!Object.values(scene.layers).some(l => l.visible)) {
        const other = Object.values(scene.layers).find(l => l !== layer);
        (other || layer).visible = true;
      }
      const restyle = !!scene.selected;
      scene.selected = null;
      renderScene(false, restyle);
    });
  }
}
