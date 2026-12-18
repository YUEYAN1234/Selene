// One viewport-sized snow field persists across the mountain and the workspace.
(() => {
  const sky = document.getElementById("sky");
  const canvas = document.getElementById("snow");
  const toggle = document.getElementById("skyToggle");
  const link = document.getElementById("workspaceLink");
  const workspace = document.getElementById("workbench");
  const dialog = document.getElementById("structureModal");
  const motion = matchMedia("(prefers-reduced-motion: reduce)");

  document.getElementById("historySelect").addEventListener("change", event => {
    if (event.target.value && sky.getBoundingClientRect().bottom > innerHeight * .5) {
      workspace.scrollIntoView();
    }
  });
  const ctx = canvas.getContext("2d");
  const flakes = [];
  const tau = Math.PI * 2;
  const wind = {x: 0, y: 0, last: -Infinity, trail: []};
  let width = 0, height = 0, frame, last = 0, time = 0;
  let cameraY = window.scrollY;
  let paused = motion.matches, inWorkspace = false;
  new IntersectionObserver(([entry]) => {
    inWorkspace = entry.intersectionRatio < .5;
    link.href = inWorkspace ? "#home" : "#workbench";
    link.querySelector("span").textContent = inWorkspace ? "返回首页" : "进入工作台";
    document.body.classList.toggle("at-workbench", inWorkspace);
  }, {threshold: .5}).observe(sky);
  if (!ctx) {
    toggle.hidden = true;
    return;
  }

  // Soft white points at three depths, with a different focus at each depth.
  function texture(focus) {
    const sprite = document.createElement("canvas");
    sprite.width = sprite.height = 48;
    const c = sprite.getContext("2d");
    const light = c.createRadialGradient(24,24,0,24,24,24);
    light.addColorStop(0, "#fff");
    light.addColorStop(focus, "#ffffffc9");
    light.addColorStop((1+focus)/2, "#ffffff4d");
    light.addColorStop(1, "#ffffff00");
    c.fillStyle = light;
    c.fillRect(0,0,48,48);
    return sprite;
  }
  const powder = texture(.55);
  const soft = texture(.3);
  const blur = texture(.035);

  function createFlake() {
    const z = Math.random();
    return {
      x: Math.random()*width, y: Math.random()*height,
      // Leave a steady layer of snow falling even during continuous swipes.
      interactive: Math.random() < .6, vx: 0, vy: 0, offsetX: 0, offsetY: 0,
      depth: z, speed: 18 + z*z*64 + Math.random()*20, phase: Math.random()*tau,
      size: z > .966 ? 10 + Math.random()*13 : 1.8 + 7*z**3,
      alpha: z > .966 ? .2 + Math.random()*.37 : .4 + Math.random()*.56,
      sprite: z > .966 ? blur : z > .75 ? soft : powder
    };
  }

  // Use the whole swept line, including the gaps between pointer events.
  function disturb(flake, stroke) {
    const {x, y, dx, dy, length} = stroke;
    const u = Math.min(1, Math.max(0, ((flake.x-x)*dx + (flake.y-y)*dy) / (length*length)));
    const a = flake.x-x-dx*u, b = flake.y-y-dy*u;
    const radius = Math.min(135, width*.24);
    const falloff = 1-(a*a+b*b)/(radius*radius);
    if (falloff <= 0) return;
    const impulse = Math.min(80, length)*falloff**2*(.6+flake.depth);
    flake.vx += impulse*(1.4*dx/length + 3*a/radius - b/radius);
    flake.vy += impulse*(dy/length + 3*b/radius + a/radius - 1.1);
  }

  function draw(dt) {
    ctx.clearRect(0,0,width,height);
    const scroll = window.scrollY - cameraY;
    cameraY = window.scrollY;
    const scale = Math.min(1.25, Math.max(.74, Math.sqrt(width*height/1100000)));
    const damping = Math.exp(-3.6*dt);
    const recovery = 1 - Math.exp(-2.8*dt);
    const breeze = 6 + 9*Math.sin(time*.54);
    for (const f of flakes) {
      if (f.interactive) {
        for (const stroke of wind.trail) disturb(f, stroke);
        f.vx = Math.max(-380, Math.min(380, f.vx))*damping;
        f.vy = Math.max(-290, Math.min(290, f.vy))*damping;
        // Decay only the pointer displacement, preserving natural drift and scroll.
        const dx = dt*f.vx - f.offsetX*recovery;
        const dy = dt*f.vy - f.offsetY*recovery;
        f.offsetX += dx;
        f.offsetY += dy;
        f.x += dx;
        f.y += dy;
      }
      const wave = Math.sin(time*(.64+f.depth*.6) + f.phase);
      f.x += dt*(breeze + 15*wave)*(.55+f.depth);
      // Keep the flake in screen coordinates for pointer interaction. Nearer
      // flakes travel farther, wrapping in either direction on page jumps.
      f.y -= scroll * (.38 + .62*f.depth);
      f.y += dt*(f.speed*scale + wave*4);
      f.y -= Math.floor((f.y+16)/(height+32))*(height+32);
      if (f.x < -16) f.x += width+32;
      if (f.x > width+16) f.x -= width+32;
      const size = f.size*scale;
      ctx.globalAlpha = f.alpha;
      ctx.drawImage(f.sprite, f.x-size/2, f.y-size/2, size, size);
    }
    wind.trail.length = 0;
  }

  function animate(now) {
    // Leave more time for WebGL while working with structures.
    if (window.scrollY !== cameraY || now-last >= (inWorkspace ? 32 : 15)) {
      const dt = Math.min((now-last)/1000, .08);
      time += dt;
      last = now;
      draw(dt);
    }
    frame = requestAnimationFrame(animate);
  }
  function refresh() {
    cancelAnimationFrame(frame);
    wind.trail.length = 0;
    wind.last = -Infinity;
    cameraY = window.scrollY;
    if (paused || document.hidden || dialog.open || !width || !height) return;
    last = performance.now();
    frame = requestAnimationFrame(animate);
  }
  function resize() {
    const w = canvas.clientWidth, h = canvas.clientHeight;
    if (!w || !h) return;
    for (const f of flakes) {
      f.x *= w/width;
      f.y *= h/height;
      f.offsetX *= w/width;
      f.offsetY *= h/height;
    }
    width = w;
    height = h;
    const dpr = Math.min(devicePixelRatio, 2, Math.sqrt(3000000/(w*h)));
    canvas.width = Math.round(w*dpr);
    canvas.height = Math.round(h*dpr);
    ctx.setTransform(dpr,0,0,dpr,0,0);
    const count = Math.min(1850, Math.max(240, Math.round(w*h/1150)));
    if (flakes.length > count) flakes.length = count;
    while (flakes.length < count) flakes.push(createFlake());
    draw(0);
    refresh();
  }
  function updateToggle() {
    toggle.classList.toggle("paused",paused);
    toggle.title = paused ? "播放飘雪动画" : "暂停飘雪动画";
    toggle.setAttribute("aria-label", toggle.title);
    refresh();
  }
  window.addEventListener("pointermove", event => {
    if (paused || dialog.open || event.target.closest(".viewer-wrap, button, input, select, a")) {
      wind.last = -Infinity;
      return;
    }
    const {clientX:x, clientY:y, timeStamp:now} = event;
    const dx = x-wind.x, dy = y-wind.y, length = Math.hypot(dx, dy);
    if (now-wind.last < 120 && length > 0 && wind.trail.length < 12) {
      wind.trail.push({x:wind.x, y:wind.y, dx, dy, length});
    }
    Object.assign(wind, {x, y, last:now});
  }, {passive:true});
  toggle.addEventListener("click", () => { paused = !paused; updateToggle(); });
  motion.addEventListener("change", () => { paused = motion.matches; updateToggle(); });
  document.addEventListener("visibilitychange", refresh);
  new MutationObserver(refresh).observe(dialog, {attributes:true, attributeFilter:["open"]});
  new ResizeObserver(resize).observe(canvas);
  updateToggle();
})();
