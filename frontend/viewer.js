// Common camera controls for the workspace, comparison and pose viewers.
// Only a stationary pointer triggers a 3D hit test. Drag events collect deltas
// and update the camera at most once per animation frame.
function bindCamera(element, {move, inspect, leave, reset}) {
  const pointers = new Map();
  let frame = 0, hoverTimer, spinning = false, visible = false, last = 0;
  let dx = 0, dy = 0, pan = false, zoom = 0, tap = null;
  const request = () => { if (!frame) frame = requestAnimationFrame(paint); };

  function paint(now) {
    frame = 0;
    if (spinning && visible && !pointers.size && !document.hidden) {
      dx += Math.min(now-last, 42) * element.clientHeight / 15000;
      pan = false;
      request();
    }
    last = now;
    if (dx || dy || zoom) move(dx, dy, pan, Math.exp(Math.max(-1, Math.min(1, zoom))));
    dx = dy = zoom = 0;
  }
  function hide() {
    clearTimeout(hoverTimer);
    leave();
  }
  function stop() {
    hide();
    cancelAnimationFrame(frame);
    frame = dx = dy = zoom = 0;
    pointers.clear();
    element.classList.remove("dragging");
    tap = null;
  }
  element.addEventListener("pointerdown", e => {
    hide();
    element.setPointerCapture(e.pointerId);
    if (!pointers.size) {
      pan = e.button !== 0 || e.ctrlKey || e.shiftKey;
      tap = pan ? null : e;
    } else tap = null;
    pointers.set(e.pointerId, e);
  });
  element.addEventListener("pointermove", e => {
    const prev = pointers.get(e.pointerId);
    if (!prev) {
      if (e.pointerType === "mouse" && !pointers.size && !spinning) {
        hide();
        hoverTimer = setTimeout(() => inspect(e, false), 125);
      }
      return;
    }
    if (tap && Math.hypot(e.clientX-tap.clientX, e.clientY-tap.clientY) < 4) return;
    tap = null;
    element.classList.add("dragging");
    if (pointers.size === 2) {
      const other = [...pointers.values()].find(p => p.pointerId !== e.pointerId);
      const distance = p => Math.max(8, Math.hypot(p.clientX-other.clientX, p.clientY-other.clientY));
      zoom += Math.log(distance(e)/distance(prev));
    } else if (pointers.size === 1) {
      dx += e.clientX - prev.clientX;
      dy += e.clientY - prev.clientY;
    }
    pointers.set(e.pointerId, e);
    request();
  });
  function release(e) {
    if (!pointers.delete(e.pointerId)) return;
    if (tap && e.type === "pointerup") inspect(e, true);
    tap = null;
    if (!pointers.size) {
      element.classList.remove("dragging");
      if (spinning && visible) request();
    }
  }
  for (const name of ["pointerup", "pointercancel", "lostpointercapture"]) {
    element.addEventListener(name, release);
  }
  element.addEventListener("pointerleave", hide);
  element.addEventListener("contextmenu", e => e.preventDefault());
  element.addEventListener("wheel", e => {
    e.preventDefault();
    hide();
    const unit = e.deltaMode === 1 ? 16 : e.deltaMode === 2 ? element.clientHeight : 1;
    zoom -= Math.min(240, Math.max(-240, e.deltaY*unit)) * (e.ctrlKey ? .008 : .0016);
    request();
  }, {passive:false});
  element.addEventListener("keydown", e => {
    const key = e.key;
    if (key === "Home") reset();
    else if (["+", "=", "-"].includes(key)) zoom += key === "-" ? -.16 : .16;
    else if (key.startsWith("Arrow")) {
      pan = e.shiftKey;
      dx += (key === "ArrowRight" ? 20 : key === "ArrowLeft" ? -20 : 0);
      dy += (key === "ArrowDown" ? 20 : key === "ArrowUp" ? -20 : 0);
    } else return;
    e.preventDefault();
    hide();
    request();
  });
  document.addEventListener("visibilitychange", () => {
    if (document.hidden) stop();
    else if (visible && spinning) request();
  });
  new IntersectionObserver(([entry]) => {
    visible = entry.isIntersecting;
    if (!visible) stop();
    else if (spinning) request();
  }).observe(element);
  return {
    spin(active) {
      spinning = active;
      hide();
      if (active && visible) request();
    },
    stop, hide
  };
}

const moleculeColors = {
  protein: "#82caff", refold: "#cf9aff", partner: "#52e0c2",
  contact: "#ffbb4d", selected: "#ff7895",
};

function ballAndStick(carbon, size = 1) {
  const colors = {C:carbon, N:"#6587ff", O:"#ff5c68", S:"#ffe36c", P:"#ff984b", H:"#f2f6ff"};
  const colorfunc = atom => colors[atom.elem] || atom.color;
  return {stick:{radius:.16*size, colorfunc}, sphere:{scale:.26*size, colorfunc}};
}

function styleStructure(model, {color, chains = [], ligand = false}, style) {
  const ribbon = color => ({cartoon:{color, arrows:true, style:"oval", thickness:.38}});
  const appearance = (shade, small) => {
    if (style === "line") return {line:{color:shade}};
    if (style === "ball" || small) return ballAndStick(shade, small ? 1 : .68);
    return ribbon(shade);
  };
  model.setStyle({}, appearance(color, ligand));
  if (ligand) return;
  for (const ch of chains) {
    const small = ch.type === "ligand" || ch.n_res === 1;
    model.setStyle({chain:ch.chain}, appearance(ch.color || moleculeColors.partner, small));
  }
  // Preserve small hetero components even when chain metadata is absent.
  model.setStyle({hetflag:true}, appearance(moleculeColors.partner, true));
}

function createStructureView(element, {preview, onAtom, onLeave, reset}) {
  const viewer = $3Dmol.createViewer(element, {
    backgroundColor:"#08121f", nomouse:true, cartoonQuality:12,
    antialias:devicePixelRatio <= 1.2, lowerZoomLimit:6, upperZoomLimit:5000,
    minimumZoomToDistance: preview ? 5 : 11
  });
  const isPreview = () => preview && !preview.hidden;
  let visibleModels = [];
  let restoreTimer;
  // 3Dmol supersamples at low pixel densities. Keep the CSS box, projection
  // and picking coordinates fixed and only lower the moving framebuffer size.
  function interactiveResolution() {
    const canvas = viewer.getCanvas();
    const renderer = viewer.getRenderer();
    if (!restoreTimer && canvas.width*canvas.height <= 900000) return;
    if (!restoreTimer) {
      const w = element.clientWidth, h = element.clientHeight;
      const scale = Math.min(1.15, Math.sqrt(760000/(w*h))) / renderer.devicePixelRatio;
      renderer.setSize(Math.round(w*scale), Math.round(h*scale));
      canvas.style.width = canvas.style.height = "100%";
    }
    clearTimeout(restoreTimer);
    restoreTimer = setTimeout(() => {
      restoreTimer = null;
      if (element.clientWidth > 2 && element.clientHeight > 2) {
        renderer.setSize(element.clientWidth, element.clientHeight);
        viewer.setView(viewer.getView());
      }
    }, 165);
  }
  function resetView() {
    if (isPreview()) {
      window.moleculePreview?.reset();
    } else if (visibleModels.length) {
      // Numeric IDs avoid traversing rendered geometry when 3Dmol clones a selection.
      viewer.zoomTo({model:visibleModels.map(model => model.getID())});
      viewer.setView([...viewer.getView().slice(0,4), 0,0,0,1]);
      if (element.clientWidth < element.clientHeight) viewer.zoom(element.clientWidth/element.clientHeight);
    }
  }
  let pickable = [];
  const camera = bindCamera(element, {
    reset,
    leave:onLeave,
    inspect(event, click) {
      if (isPreview() || !pickable.length) return;
      const rect = element.getBoundingClientRect();
      const x = event.clientX-rect.left, y = event.clientY-rect.top;
      const hit = viewer.targetedObjects(2*x/rect.width-1, 1-2*y/rect.height, pickable)[0];
      if (hit) onAtom(hit.clickable, click, x, y);
      else onLeave();
    },
    move(dx, dy, pan, factor) {
      if (isPreview()) {
        window.moleculePreview?.move(dx, dy, pan, factor);
        return;
      }
      interactiveResolution();
      const distance = Math.hypot(dx,dy);
      if (distance && pan) viewer.translateScene(dx,dy);
      else if (distance) {
        viewer.rotate(180*distance / Math.min(element.clientWidth,element.clientHeight),
          {vx:dy/distance, vy:dx/distance, vz:0});
      }
      if (factor !== 1) viewer.zoom(factor);
    }
  });
  return {
    viewer, camera,
    clear() {
      camera.hide();
      pickable = [];
      visibleModels = [];
      viewer.clear();
    },
    add(data) {
      const model = viewer.addModel(data, "pdb");
      if (!model.selectedAtoms({}).length) throw new Error("文件中没有可显示的原子");
      // Build the picking geometry together with the styles. Pointer handling
      // above uses the public raycaster directly, including for touch taps.
      model.setClickable({}, true, () => {});
      return model;
    },
    render(models, fit = false) {
      camera.hide();
      pickable = models.flatMap(model => model.selectedAtoms({}));
      visibleModels = models;
      if (fit) resetView();
      viewer.render();
    },
    reset() {
      camera.hide();
      resetView();
    }
  };
}

async function fetchStructure(url, signal) {
  const response = await fetch(url, {signal});
  if (!response.ok) throw new Error("结构文件读取失败");
  return response.text();
}

function positionTooltip(tip, x, y) {
  const wrap = tip.parentElement;
  tip.style.left = Math.max(8, Math.min(x+14, wrap.clientWidth-tip.offsetWidth-8)) + "px";
  tip.style.top = Math.max(8, Math.min(y+14, wrap.clientHeight-tip.offsetHeight-8)) + "px";
}
