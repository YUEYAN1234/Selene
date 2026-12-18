// Decorative illustration only. Its coordinates never enter the structure viewer.
(() => {
  const canvas = document.getElementById("moleculeArt");
  const ctx = canvas.getContext("2d");
  if (!ctx) return;

  const motion = matchMedia("(prefers-reduced-motion: reduce)");
  const tau = 2 * Math.PI;
  const palette = {
    blue: ["#e4f9ff", "#83caff", "#367eaf", "#0d2f4e", "#76cdff"],
    ice: ["#ffffff", "#ecf9ff", "#94acbe", "#394955", "#d8f2ff"],
    aqua: ["#faffff", "#a8e7f7", "#548eaa", "#183b53", "#aff4ff"],
    pearl: ["#fffefa", "#ffecd9", "#caad91", "#513f37", "#ffdfc6"],
  };

  // Pre-render one glossy sphere per material at high resolution.
  function sphere([light, mid, base, dark, rim]) {
    const sprite = document.createElement("canvas");
    sprite.width = sprite.height = 384;
    const c = sprite.getContext("2d");
    c.translate(192, 192);
    c.scale(128, 128);
    function shade(x, y, r, stops) {
      const grad = c.createRadialGradient(x, y, 0, x, y, r);
      for (const [offset, color] of stops) grad.addColorStop(offset, color);
      c.fillStyle = grad;
      c.fillRect(-3, -3, 6, 6);
    }
    shade(0, 0, 1.5, [[0, base + "aa"], [.6, base + "60"], [1, base + "00"]]);
    c.beginPath();
    c.arc(0, 0, 1, 0, tau);
    c.clip();
    shade(-.37, -.53, 1.6, [[0,light], [.24,mid], [.5,base], [.78,dark], [1,mid]]);
    shade(.23, .31, 1.1, [[0,dark + "a0"], [.68,dark + "00"], [1,light + "36"]]);
    shade(.25, .78, .81, [[0,rim], [.19,mid + "df"], [.53,base + "47"], [1,base + "00"]]);
    shade(0, 0, 1, [[0,base + "00"], [.74,mid + "00"], [.89,mid + "52"], [.97,light + "b9"], [1,mid]]);
    c.save();
    c.rotate(-.57);
    c.scale(1,.42);
    shade(0, -1.4, .67, [[0,"#fff"], [.21,"#fffffff2"], [.51,light + "77"], [1,light + "00"]]);
    c.restore();
    function glint(x, y, w, h, angle, color) {
      c.fillStyle = color;
      c.beginPath();
      c.ellipse(x, y, w, h, angle, 0, tau);
      c.fill();
    }
    glint(-.38,-.62,.185,.076,-.55,"#ffffffed");
    glint(-.64,-.40,.066,.039,-.9,"#ffffff9f");
    glint(.8,-.17,.051,.24,-.23,light+"88");
    glint(.42,.78,.17,.027,-.49,light+"99");
    return sprite;
  }
  const materials = Object.fromEntries(Object.entries(palette).map(([key, colors]) => [key, sphere(colors)]));

  // x, y, depth, radius, material, neighbours
  const points = [
    [-103, 18, 30, 39, "blue", [1, 5, 6, 9]],
    [-56, -74, -9, 30, "aqua", [2, 11]],
    [55, -61, 28, 44, "blue", [3, 12, 15]],
    [114, 24, -14, 32, "blue", [4, 16]],
    [46, 103, -48, 26, "aqua", [5, 18]],
    [-26, 65, 74, 32, "ice", [19]],
    [-198, -33, -33, 27, "pearl", [7,8]],
    [-262, 7, -9, 16, "ice", []],
    [-195, -104, -69, 18, "ice", []],
    [-179, 94, 16, 25, "aqua", [10]],
    [-244, 84, 44, 15, "ice", []],
    [-96, -138, -55, 17, "ice", []],
    [151, -109, -22, 28, "blue", [13,14]],
    [215, -77, 7, 19, "aqua", []],
    [157, -166, -53, 14, "ice", []],
    [15, -131, 79, 17, "ice", []],
    [222, 17, 33, 30, "pearl", [17,20]],
    [266, 71, -4, 16, "ice", []],
    [89, 153, -7, 16, "ice", []],
    [-77, 128, 88, 17, "ice", []],
    [267, -33, 71, 15, "ice", []],
  ];

  function link(a, b) {
    const dx = b.x - a.x, dy = b.y - a.y;
    const length = Math.hypot(dx, dy);
    const width = Math.min(a.r, b.r) * .27;
    ctx.save();
    ctx.translate(a.x, a.y);
    ctx.rotate(Math.atan2(dy, dx));
    const g = ctx.createLinearGradient(0, -width, 0, width);
    const stops = ["#53728f", "#b6ddf5", "#ffffff", "#90b5cf", "#4f7390", "#334b61", "#96b4cc"];
    stops.forEach((color, i) => g.addColorStop(i / (stops.length - 1), color));
    ctx.fillStyle = g;
    ctx.fillRect(0, -width, length, width * 2);
    const shadow = ctx.createLinearGradient(0, 0, length, 0);
    shadow.addColorStop(0, "#091521");
    shadow.addColorStop(.48, "#5586a700");
    shadow.addColorStop(1, "#091521");
    ctx.fillStyle = shadow;
    ctx.fillRect(0, -width, length, width * 2);
    ctx.restore();
  }

  const orbitView = {yaw:0, pitch:0, zoom:1, x:0, y:0};
  function model(time) {
    const pitch = orbitView.pitch + .14 * Math.sin(time * .63);
    const yaw = orbitView.yaw + .27 * Math.sin(time * .45);
    const projected = points.map(([x, y, z, r, material]) => {
      const u = x * Math.cos(yaw) + z * Math.sin(yaw);
      const v = z * Math.cos(yaw) - x * Math.sin(yaw);
      const depth = v * Math.cos(pitch) + y * Math.sin(pitch);
      const scale = 1100 / (1100 - depth);
      return { x: u * scale, y: (y * Math.cos(pitch) - v * Math.sin(pitch)) * scale, z: depth, r: r * scale, material };
    });
    points.forEach((point, i) => point[5].forEach(j => link(projected[i], projected[j])));
    projected.sort((a,b) => a.z - b.z);
    for (const { x, y, r, material } of projected) {
      ctx.drawImage(materials[material], x - 1.5*r, y - 1.5*r, r*3, r*3);
    }
  }

  function orbit(rx, ry, angle, phase, color) {
    ctx.save();
    ctx.rotate(angle);
    const g = ctx.createLinearGradient(-rx, 0, rx, 0);
    g.addColorStop(0, color + "70");
    g.addColorStop(.5, color + "0c");
    g.addColorStop(1, color + "61");
    ctx.strokeStyle = g;
    ctx.lineWidth = .95;
    ctx.beginPath();
    ctx.ellipse(0, 0, rx, ry, 0, 0, tau);
    ctx.stroke();
    for (let i = 0; i < 3; i++) {
      const t = phase + i * tau / 3;
      ctx.shadowBlur = 12;
      ctx.shadowColor = color;
      ctx.fillStyle = i === 0 ? "#d6f6ff" : color;
      ctx.beginPath();
      ctx.arc(rx * Math.cos(t), ry * Math.sin(t), i === 0 ? 3.1 : 2, 0, tau);
      ctx.fill();
    }
    ctx.restore();
  }

  let width, height, frame, time = 0, last = 0, visible = false;
  function draw() {
    ctx.clearRect(0, 0, width, height);
    ctx.save();
    const scale = Math.min(width / 755, height / 465);
    ctx.translate(width * .5, height * .465);
    ctx.scale(scale, scale);
    orbit(335, 131, -.29, time * .095 + .35, "#82bdec");
    orbit(300, 160, .32, -time * .08 + 3.3, "#bbb9b6");
    ctx.translate(0, 5 * Math.sin(time * .85));
    ctx.translate(orbitView.x / scale, orbitView.y / scale);
    ctx.scale(orbitView.zoom, orbitView.zoom);
    model(time);
    ctx.restore();
  }
  window.moleculePreview = {
    move(dx, dy, pan, factor) {
      if (pan) {
        orbitView.x += dx;
        orbitView.y += dy;
      } else {
        orbitView.yaw += dx * Math.PI/height;
        orbitView.pitch += dy * Math.PI/height;
      }
      orbitView.zoom = Math.max(.35, Math.min(4, orbitView.zoom*factor));
      draw();
    },
    reset() {
      Object.assign(orbitView, {yaw:0, pitch:0, zoom:1, x:0, y:0});
      time = 0;
      draw();
    }
  };
  function animate(now) {
    if (now - last >= 32) {
      time += Math.min(65, now - last) / 1000;
      last = now;
      draw();
    }
    frame = requestAnimationFrame(animate);
  }
  const dialog = document.getElementById("structureModal");
  new MutationObserver(refresh).observe(dialog, {attributes:true, attributeFilter:["open"]});
  function refresh() {
    cancelAnimationFrame(frame);
    if (document.hidden || dialog.open || !visible || !width || !height) return;
    draw();
    if (!motion.matches) frame = requestAnimationFrame(animate);
  }
  new ResizeObserver(([entry]) => {
    ({ width, height } = entry.contentRect);
    const dpr = Math.min(devicePixelRatio, 2);
    canvas.width = Math.round(width * dpr);
    canvas.height = Math.round(height * dpr);
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.imageSmoothingQuality = "medium";
    refresh();
  }).observe(canvas);
  new IntersectionObserver(([entry]) => {
    visible = entry.isIntersecting;
    refresh();
  }).observe(canvas);
  motion.addEventListener("change", refresh);
  document.addEventListener("visibilitychange", refresh);
})();
