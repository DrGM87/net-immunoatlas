/* NET-ImmunoAtlas 3D scenes (three.js r147, classic build).
   Author: A. Z. Abdelaal, MBBCh, PGD | github.com/DrGM87
   Two scenes: the SSTR2 AlphaFold fold with EpiRank hotspots, and the 3D gene window. */
(function () {
  'use strict';
  var T = window.THREE;
  var hasThree = !!T;
  var REDUCED = false;
  try { REDUCED = window.matchMedia('(prefers-reduced-motion: reduce)').matches; } catch (e) { REDUCED = false; }

  if (!hasThree) {
    window.Atlas3D = { available: function () { return false; }, mountHeroProtein: function () { return null; }, mountProtein: function () { return null; }, mountWindow: function () { return null; } };
    return;
  }

  var COLORS = {
    ext: 0x2E5BFF, tm: 0x7E8BA1, cyt: 0xA08CF7, juxta: 0x3CC0AE,
    hotLo: 0xF3A53A, hotHi: 0xE5484D, ok: 0x0F9D8C, bad: 0xDC3B2E,
    clean: 0x0F9D8C, caution: 0xE19000, high: 0xDC3B2E, unknown: 0x94A3B8
  };
  var TIER_HEX = { CLEAN_VITAL_WINDOW: COLORS.clean, MODERATE_CAUTION: COLORS.caution, HIGH_OFF_TUMOR_RISK: COLORS.high, UNKNOWN: COLORS.unknown };

  var scenes = [];
  var loopStarted = false;
  function startLoop() {
    if (loopStarted) return;
    loopStarted = true;
    var last = performance.now();
    function frame(now) {
      var dt = Math.min(0.05, (now - last) / 1000); last = now;
      for (var i = 0; i < scenes.length; i++) {
        var s = scenes[i];
        if (s && s.alive) { try { s.tick(dt); } catch (e) { window.__sceneErr = String((e && e.stack) || e); } }
      }
      requestAnimationFrame(frame);
    }
    requestAnimationFrame(frame);
  }

  function makeRenderer(container) {
    var renderer;
    try {
      renderer = new T.WebGLRenderer({ antialias: true, alpha: true, powerPreference: 'high-performance' });
    } catch (e) { return null; }
    renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
    renderer.setClearColor(0x000000, 0);
    renderer.domElement.style.position = 'absolute';
    renderer.domElement.style.inset = '0';
    renderer.domElement.style.width = '100%';
    renderer.domElement.style.height = '100%';
    container.appendChild(renderer.domElement);
    return renderer;
  }

  function spriteText(text, color, sizePx) {
    var pad = 8, fs = sizePx || 40;
    var c = document.createElement('canvas');
    var ctx = c.getContext('2d');
    ctx.font = '600 ' + fs + 'px "IBM Plex Mono", monospace';
    var w = Math.ceil(ctx.measureText(text).width) + pad * 2;
    c.width = w; c.height = fs + pad * 2;
    ctx = c.getContext('2d');
    ctx.font = '600 ' + fs + 'px "IBM Plex Mono", monospace';
    ctx.fillStyle = color || '#3B4150';
    ctx.textBaseline = 'middle';
    ctx.fillText(text, pad, c.height / 2 + 1);
    var tex = new T.CanvasTexture(c);
    tex.minFilter = T.LinearFilter;
    var mat = new T.SpriteMaterial({ map: tex, transparent: true, depthWrite: false });
    var sp = new T.Sprite(mat);
    sp.userData = { aspect: c.width / c.height };
    return sp;
  }
  function scaleSprite(sp, worldHeight) { sp.scale.set(worldHeight * sp.userData.aspect, worldHeight, 1); }

  function addLights(scene) {
    var hemi = new T.HemisphereLight(0xffffff, 0xd8d3c4, 0.82);
    scene.add(hemi);
    var d1 = new T.DirectionalLight(0xffffff, 0.72); d1.position.set(6, 12, 9); scene.add(d1);
    var d2 = new T.DirectionalLight(0x8fb0ff, 0.34); d2.position.set(-9, -5, -7); scene.add(d2);
    var d3 = new T.DirectionalLight(0xfff0d8, 0.28); d3.position.set(2, -6, 8); scene.add(d3);
  }

  function watchVisibility(el, cb) {
    if (!('IntersectionObserver' in window)) { cb(true); return null; }
    var io = new IntersectionObserver(function (entries) {
      for (var i = 0; i < entries.length; i++) cb(entries[i].isIntersecting);
    }, { rootMargin: '80px' });
    io.observe(el);
    return io;
  }

  function disposeObject(root) {
    root.traverse(function (o) {
      if (o.geometry) o.geometry.dispose();
      if (o.material) {
        var mats = Array.isArray(o.material) ? o.material : [o.material];
        mats.forEach(function (m) {
          if (m.map) m.map.dispose();
          m.dispose();
        });
      }
    });
  }

  // ====================================================================== SSTR2 fold
  function foldPoints(fold) {
    // swap axes so the extracellular side faces up: (x, y, z) -> (x, -z, y)
    var pts = fold.positions.map(function (p) { return new T.Vector3(p[0], -p[2], p[1]); });
    var c = new T.Vector3();
    pts.forEach(function (p) { c.add(p); });
    c.multiplyScalar(1 / pts.length);
    var maxR = 0.0001;
    pts.forEach(function (p) { p.sub(c); maxR = Math.max(maxR, p.length()); });
    var s = 10.4 / maxR;
    pts.forEach(function (p) { p.multiplyScalar(s); });
    pts._xform = { c: c, s: s };
    return pts;
  }

  function topoColor(topo) {
    if (topo === 'Extracellular') return new T.Color(COLORS.ext);
    if (topo === 'Transmembrane') return new T.Color(COLORS.tm);
    if (topo === 'Cytoplasmic') return new T.Color(COLORS.cyt);
    if (topo === 'Juxtamembrane') return new T.Color(COLORS.juxta);
    return new T.Color(COLORS.tm);
  }

  function buildProteinScene(container, opts) {
    opts = opts || {};
    var fold = window.__SSTR2_FOLD__;
    var residues = opts.residues || [];
    if (!fold || !residues.length) return null;
    var renderer = makeRenderer(container);
    if (!renderer) return null;

    var scene = new T.Scene();
    var camera = new T.PerspectiveCamera(34, 1, 0.1, 200);
    camera.position.set(0, 1.4, 37);
    addLights(scene);

    var controls = new T.OrbitControls(camera, renderer.domElement);
    controls.enableDamping = true; controls.dampingFactor = 0.08;
    controls.enablePan = false; controls.minDistance = 16; controls.maxDistance = 52;
    controls.rotateSpeed = 0.8; controls.zoomSpeed = 0.7;
    controls.target.set(0, 0.2, 0);

    var group = new T.Group();
    scene.add(group);

    var pts = foldPoints(fold);
    var curve = new T.CatmullRomCurve3(pts, false, 'catmullrom', 0.5);
    var SEG = 560, RAD = 6, TUBE_R = opts.tubeRadius || 0.46;
    var tubeGeo = new T.TubeGeometry(curve, SEG, TUBE_R, RAD, false);
    var posAttr = tubeGeo.attributes.position;
    var colors = new Float32Array(posAttr.count * 3);
    var tmp = new T.Color();
    for (var i = 0; i < posAttr.count; i++) {
      var seg = Math.floor(i / (RAD + 1));
      var rIdx = Math.min(pts.length - 1, Math.round((seg / SEG) * (pts.length - 1)));
      var rec = residues[rIdx];
      tmp.copy(topoColor(rec && rec.topology));
      colors[i * 3] = tmp.r; colors[i * 3 + 1] = tmp.g; colors[i * 3 + 2] = tmp.b;
    }
    tubeGeo.setAttribute('color', new T.BufferAttribute(colors, 3));
    var topoCols = colors;
    var rsaCols = null;
    if (opts.rsa && opts.rsa.length) {
      var rsaBuried = new T.Color(0x9AA3B5), rsaExposed = new T.Color(COLORS.ext);
      rsaCols = new Float32Array(posAttr.count * 3);
      for (var ri = 0; ri < posAttr.count; ri++) {
        var rseg = Math.floor(ri / (RAD + 1));
        var rpos = Math.min(pts.length - 1, Math.round((rseg / SEG) * (pts.length - 1)));
        var rv = opts.rsa[rpos]; if (rv === undefined || rv === null) rv = 0.2;
        tmp.copy(rsaBuried).lerp(rsaExposed, Math.max(0, Math.min(1, (rv - 0.05) / 0.55)));
        rsaCols[ri * 3] = tmp.r; rsaCols[ri * 3 + 1] = tmp.g; rsaCols[ri * 3 + 2] = tmp.b;
      }
    }
    var tubeMat = new T.MeshStandardMaterial({ vertexColors: true, roughness: 0.55, metalness: 0.04 });
    var tube = new T.Mesh(tubeGeo, tubeMat);
    group.add(tube);

    // glow texture for halos
    function haloTexture() {
      var c = document.createElement('canvas'); c.width = c.height = 128;
      var g = c.getContext('2d');
      var grd = g.createRadialGradient(64, 64, 2, 64, 64, 64);
      grd.addColorStop(0, 'rgba(255,255,255,1)');
      grd.addColorStop(0.35, 'rgba(255,255,255,0.55)');
      grd.addColorStop(1, 'rgba(255,255,255,0)');
      g.fillStyle = grd; g.fillRect(0, 0, 128, 128);
      return new T.CanvasTexture(c);
    }
    var haloTex = haloTexture();

    // ---- hotspot spheres (mode: hotspot)
    var hotGroup = new T.Group(); group.add(hotGroup);
    var pickables = [];
    var HOT_CUT = opts.hotCut || 66;
    var hotRecs = [];
    var hotLo = HOT_CUT, hotHi = 74;
    residues.forEach(function (r) { if (r.max_epirank >= HOT_CUT) { hotRecs.push(r); if (r.max_epirank > hotHi) hotHi = r.max_epirank; } });
    hotRecs.forEach(function (r) {
      var p = pts[r.pos - 1]; if (!p) return;
      var t = Math.max(0, Math.min(1, (r.max_epirank - hotLo) / Math.max(0.001, hotHi - hotLo)));
      var col = new T.Color(COLORS.hotLo).lerp(new T.Color(COLORS.hotHi), t);
      var rad = 0.44 + t * 0.52;
      var mat = new T.MeshStandardMaterial({ color: col, roughness: 0.32, metalness: 0.05, emissive: col.clone().multiplyScalar(0.35) });
      var m = new T.Mesh(new T.SphereGeometry(rad, 18, 14), mat);
      m.position.copy(p);
      m.userData = { kind: 'residue', pos: r.pos, baseScale: 1 };
      hotGroup.add(m);
      pickables.push(m);
      var halo = new T.Sprite(new T.SpriteMaterial({ map: haloTex, color: col, transparent: true, opacity: 0.26, depthWrite: false, blending: T.AdditiveBlending }));
      halo.position.copy(p);
      halo.scale.setScalar(rad * 3.9);
      hotGroup.add(halo);
    });

    // ---- conserved dots (mode: conserved), extracellular residues only
    var consGroup = new T.Group(); group.add(consGroup); consGroup.visible = false;
    residues.forEach(function (r) {
      if (r.topology !== 'Extracellular' && r.topology !== 'Juxtamembrane') return;
      var p = pts[r.pos - 1]; if (!p) return;
      var col = new T.Color(r.conserved_mouse ? COLORS.ok : COLORS.bad);
      var mat = new T.MeshStandardMaterial({ color: col, roughness: 0.35, metalness: 0.05, emissive: col.clone().multiplyScalar(0.30) });
      var m = new T.Mesh(new T.SphereGeometry(0.44, 14, 10), mat);
      m.position.copy(p);
      m.userData = { kind: 'residue', pos: r.pos };
      consGroup.add(m);
    });

    // ---- experimental C-alpha overlay (mode: fit), Kabsch-superposed into the model frame
    var fitGroup = new T.Group(); group.add(fitGroup); fitGroup.visible = false;
    var xf = pts._xform || null;
    if (opts.exp && opts.exp.length && xf) {
      var fitMat = new T.MeshStandardMaterial({ color: 0x14161A, roughness: 0.4, metalness: 0.08, emissive: 0x14161A, emissiveIntensity: 0.25 });
      var fitGeo = new T.SphereGeometry(0.30, 10, 8);
      opts.exp.forEach(function (e) {
        var v = new T.Vector3(e[1], -e[3], e[2]).sub(xf.c).multiplyScalar(xf.s);
        var fm = new T.Mesh(fitGeo, fitMat);
        fm.position.copy(v);
        fitGroup.add(fm);
      });
    }

    // ---- floating labels
    var labelEls = [];
    (opts.labels || []).forEach(function (lb) {
      var p = pts[lb.pos - 1]; if (!p) return;
      var div = document.createElement('div');
      div.className = 'scene-tag';
      div.textContent = lb.text;
      if (lb.dx || lb.dy) div.style.transform = 'translate(calc(-50% + ' + (lb.dx || 0) + 'px), calc(-150% + ' + (lb.dy || 0) + 'px))';
      container.appendChild(div);
      labelEls.push({ el: div, p: p.clone() });
    });

    var mode = opts.mode || 'hotspot';
    var spin = !REDUCED;
    var userActive = false;
    var resumeAt = 0;
    var visible = true;
    var raycaster = new T.Raycaster();
    var pointer = new T.Vector2(-10, -10);
    var hovered = null;
    var w = 1, h = 1;

    function resize() {
      var r = container.getBoundingClientRect();
      w = Math.max(10, r.width); h = Math.max(10, r.height);
      renderer.setSize(w, h, false);
      camera.aspect = w / h; camera.updateProjectionMatrix();
    }
    var ro = (typeof ResizeObserver !== 'undefined') ? new ResizeObserver(resize) : null;
    if (ro) ro.observe(container);
    resize();

    var io = watchVisibility(container, function (v) { visible = v; });

    function setMode(m) {
      mode = m;
      hotGroup.visible = (m === 'hotspot');
      consGroup.visible = (m === 'conserved');
      fitGroup.visible = (m === 'fit');
      var attr = tubeGeo.attributes.color;
      var src = (m === 'rsa' && rsaCols) ? rsaCols : topoCols;
      if (attr && src) {
        for (var ci = 0; ci < attr.array.length; ci++) attr.array[ci] = src[ci];
        attr.needsUpdate = true;
      }
      pickables = [];
      if (m === 'hotspot') hotGroup.children.forEach(function (o) { if (o.userData && o.userData.kind === 'residue') pickables.push(o); });
      else if (m === 'conserved') consGroup.children.forEach(function (o) { pickables.push(o); });
    }
    setMode(mode);

    function pick(ev) {
      var r = renderer.domElement.getBoundingClientRect();
      pointer.x = ((ev.clientX - r.left) / r.width) * 2 - 1;
      pointer.y = -((ev.clientY - r.top) / r.height) * 2 + 1;
      raycaster.setFromCamera(pointer, camera);
      var hits = raycaster.intersectObjects(pickables, false);
      return hits.length ? hits[0].object : null;
    }

    var downPos = null;
    renderer.domElement.addEventListener('pointerdown', function (ev) { downPos = { x: ev.clientX, y: ev.clientY }; resumeAt = Infinity; });
    renderer.domElement.addEventListener('pointerup', function (ev) {
      resumeAt = performance.now() + 2400;
      if (downPos && Math.hypot(ev.clientX - downPos.x, ev.clientY - downPos.y) < 5) {
        var obj = pick(ev);
        if (obj && opts.onPick) opts.onPick(obj.userData.pos);
      }
      downPos = null;
    });
    renderer.domElement.addEventListener('pointermove', function (ev) {
      var obj = pick(ev);
      if (hovered && hovered !== obj) { hovered.scale.setScalar(1); hovered = null; }
      renderer.domElement.style.cursor = obj ? 'pointer' : 'grab';
      if (obj) { obj.scale.setScalar(1.38); hovered = obj; }
      if (opts.onHover) {
        if (obj) opts.onHover(obj.userData.pos, ev.clientX, ev.clientY);
        else opts.onHover(null, ev.clientX, ev.clientY);
      }
    });
    renderer.domElement.addEventListener('pointerleave', function () {
      if (hovered) { hovered.scale.setScalar(1); hovered = null; }
      if (opts.onHover) opts.onHover(null, 0, 0);
    });
    controls.addEventListener('start', function () { userActive = true; });
    controls.addEventListener('end', function () { userActive = false; resumeAt = performance.now() + 1800; });

    var settle = 0.86;
    group.rotation.y = opts.startAngle || 0.55;

    function updateLabels() {
      for (var i = 0; i < labelEls.length; i++) {
        var lb = labelEls[i];
        var v = lb.p.clone().applyMatrix4(group.matrixWorld).project(camera);
        var on = v.z < 1;
        lb.el.style.display = on ? 'block' : 'none';
        if (on) {
          lb.el.style.left = ((v.x * 0.5 + 0.5) * w) + 'px';
          lb.el.style.top = ((-v.y * 0.5 + 0.5) * h) + 'px';
        }
      }
    }

    startLoop();
    var inst = {
      alive: true,
      tick: function (dt) {
        if (!visible) return;
        controls.update();
        if (spin && !userActive && performance.now() > resumeAt) group.rotation.y += dt * 0.28;
        // gentle breathing scale after mount
        if (settle < 1) { settle = Math.min(1, settle + dt * 1.4); var e = 1 - Math.pow(1 - settle, 3); group.scale.setScalar(0.92 + 0.08 * e); }
        renderer.render(scene, camera);
        updateLabels();
      },
      setMode: setMode,
      setSpin: function (on) { spin = !!on && !REDUCED; if (on) resumeAt = 0; },
      resetView: function () { controls.reset(); camera.position.set(0, 1.4, 37); group.rotation.y = 0.55; controls.target.set(0, 0.2, 0); controls.update(); },
      resize: resize,
      dispose: function () {
        inst.alive = false;
        if (ro) ro.disconnect();
        if (io) io.disconnect();
        labelEls.forEach(function (lb) { if (lb.el.parentNode) lb.el.parentNode.removeChild(lb.el); });
        disposeObject(scene);
        renderer.dispose();
        if (renderer.domElement.parentNode) renderer.domElement.parentNode.removeChild(renderer.domElement);
        controls.dispose();
        var k = scenes.indexOf(inst); if (k >= 0) scenes.splice(k, 1);
      }
    };
    scenes.push(inst);
    // initial render
    inst.tick(0);
    return inst;
  }

  // ====================================================================== 3D gene window
  function buildWindowScene(container, opts) {
    var genes = opts.genes || [];
    var renderer = makeRenderer(container);
    if (!renderer) return null;
    var scene = new T.Scene();
    var camera = new T.PerspectiveCamera(36, 1, 0.1, 300);
    camera.position.set(14.5, 10.8, 18.5);
    addLights(scene);

    var controls = new T.OrbitControls(camera, renderer.domElement);
    controls.enableDamping = true; controls.dampingFactor = 0.08;
    controls.enablePan = false; controls.minDistance = 12; controls.maxDistance = 52;
    controls.autoRotate = !REDUCED; controls.autoRotateSpeed = 0.55;
    controls.target.set(0, 0.4, 0);

    var group = new T.Group(); scene.add(group);

    // coordinate mapping
    function px(v) { return (v / 9) * 11 - 5.5; }              // vital organ max, 0..9
    function py(v) { return ((v - 2) / 10.6) * 8.8 - 4.4; }     // tumour median, 2..12.6
    function pz(v) { return ((v - 50) / 50) * 4.4; }            // percent positive, 0..100

    // floor grid + frame
    var gridMat = new T.LineBasicMaterial({ color: 0x14161a, transparent: true, opacity: 0.10 });
    var pts = [];
    var Y0 = py(2);
    for (var gx = 0; gx <= 9; gx += 1.5) {
      pts.push(new T.Vector3(px(gx), Y0, pz(0)), new T.Vector3(px(gx), Y0, pz(100)));
    }
    for (var gz = 0; gz <= 100; gz += 25) {
      pts.push(new T.Vector3(px(0), Y0, pz(gz)), new T.Vector3(px(9), Y0, pz(gz)));
    }
    group.add(new T.LineSegments(new T.BufferGeometry().setFromPoints(pts), gridMat));

    // axes lines
    var axisMat = new T.LineBasicMaterial({ color: 0x14161a, transparent: true, opacity: 0.35 });
    var ax = [
      new T.Vector3(px(0), Y0, pz(100)), new T.Vector3(px(9), Y0, pz(100)),
      new T.Vector3(px(9), Y0, pz(100)), new T.Vector3(px(9), py(12.6), pz(100)),
      new T.Vector3(px(0), Y0, pz(0)), new T.Vector3(px(0), Y0, pz(100))
    ];
    group.add(new T.LineSegments(new T.BufferGeometry().setFromPoints(ax), axisMat));

    // axis titles
    var lx = spriteText('vital-organ max  (log2)', '#3B4150', 36); scaleSprite(lx, 0.72); lx.position.set(px(4.5), Y0 - 0.85, pz(100) + 0.5); group.add(lx);
    var ly = spriteText('tumour median  (log2)', '#3B4150', 36); scaleSprite(ly, 0.72); ly.position.set(px(9) + 2.6, py(5.6), pz(100)); group.add(ly);
    var lz = spriteText('% tumours positive', '#3B4150', 36); scaleSprite(lz, 0.72); lz.position.set(px(0) - 2.4, Y0 - 0.8, pz(60)); group.add(lz);

    // safe-window slab: x <= 2.5
    var slabGeo = new T.BoxGeometry(px(2.5) - px(0), py(12.6) - Y0, pz(100) - pz(0));
    var slabMat = new T.MeshBasicMaterial({ color: 0x0F9D8C, transparent: true, opacity: 0.055, depthWrite: false });
    var slab = new T.Mesh(slabGeo, slabMat);
    slab.position.set((px(0) + px(2.5)) / 2, (Y0 + py(12.6)) / 2, (pz(0) + pz(100)) / 2);
    group.add(slab);
    var slabEdge = new T.LineSegments(new T.EdgesGeometry(slabGeo), new T.LineBasicMaterial({ color: 0x0F9D8C, transparent: true, opacity: 0.35 }));
    slabEdge.position.copy(slab.position); group.add(slabEdge);

    // gene spheres
    var pickables = [];
    genes.forEach(function (g) {
      var col = new T.Color(TIER_HEX[g.flag] || COLORS.unknown);
      var rad = 0.26 + (g.tws / 100) * 0.30;
      var mat = new T.MeshStandardMaterial({ color: col, roughness: 0.32, metalness: 0.08, emissive: col.clone().multiplyScalar(0.22), transparent: true, opacity: 0.95 });
      var m = new T.Mesh(new T.SphereGeometry(rad, 20, 16), mat);
      m.position.set(px(g.vital), py(g.median), pz(g.pct));
      m.userData = { kind: 'gene', symbol: g.symbol };
      group.add(m); pickables.push(m);
      // stem to the floor for depth
      var stem = new T.Line(new T.BufferGeometry().setFromPoints([new T.Vector3(m.position.x, Y0, m.position.z), m.position.clone()]),
        new T.LineBasicMaterial({ color: col, transparent: true, opacity: 0.22 }));
      group.add(stem);
    });

    var raycaster = new T.Raycaster();
    var pointer = new T.Vector2(-10, -10);
    var hovered = null;
    var w = 1, h = 1;

    function resize() {
      var r = container.getBoundingClientRect();
      w = Math.max(10, r.width); h = Math.max(10, r.height);
      renderer.setSize(w, h, false);
      camera.aspect = w / h; camera.updateProjectionMatrix();
    }
    var ro = (typeof ResizeObserver !== 'undefined') ? new ResizeObserver(resize) : null;
    if (ro) ro.observe(container);
    resize();
    var visible = true;
    var io = watchVisibility(container, function (v) { visible = v; });

    function pick(ev) {
      var r = renderer.domElement.getBoundingClientRect();
      pointer.x = ((ev.clientX - r.left) / r.width) * 2 - 1;
      pointer.y = -((ev.clientY - r.top) / r.height) * 2 + 1;
      raycaster.setFromCamera(pointer, camera);
      var hits = raycaster.intersectObjects(pickables, false);
      return hits.length ? hits[0].object : null;
    }
    var downPos = null;
    renderer.domElement.addEventListener('pointerdown', function (ev) { downPos = { x: ev.clientX, y: ev.clientY }; });
    renderer.domElement.addEventListener('pointerup', function (ev) {
      if (downPos && Math.hypot(ev.clientX - downPos.x, ev.clientY - downPos.y) < 5) {
        var obj = pick(ev);
        if (obj && opts.onPick) opts.onPick(obj.userData.symbol);
      }
      downPos = null;
    });
    renderer.domElement.addEventListener('pointermove', function (ev) {
      var obj = pick(ev);
      if (hovered && hovered !== obj) { hovered.scale.setScalar(1); hovered = null; }
      renderer.domElement.style.cursor = obj ? 'pointer' : 'grab';
      if (obj) { obj.scale.setScalar(1.45); hovered = obj; }
      if (opts.onHover) {
        if (obj) opts.onHover(obj.userData.symbol, ev.clientX, ev.clientY);
        else opts.onHover(null, ev.clientX, ev.clientY);
      }
    });
    renderer.domElement.addEventListener('pointerleave', function () {
      if (hovered) { hovered.scale.setScalar(1); hovered = null; }
      if (opts.onHover) opts.onHover(null, 0, 0);
    });
    controls.addEventListener('start', function () { controls.autoRotate = false; });
    controls.addEventListener('end', function () { if (!REDUCED) controls.autoRotate = true; });

    startLoop();
    var inst = {
      alive: true,
      tick: function () {
        if (!visible) return;
        controls.update();
        renderer.render(scene, camera);
      },
      resetView: function () { camera.position.set(14.5, 10.8, 18.5); controls.target.set(0, 0.4, 0); controls.update(); },
      dispose: function () {
        inst.alive = false;
        if (ro) ro.disconnect();
        if (io) io.disconnect();
        disposeObject(scene);
        renderer.dispose();
        if (renderer.domElement.parentNode) renderer.domElement.parentNode.removeChild(renderer.domElement);
        controls.dispose();
        var k = scenes.indexOf(inst); if (k >= 0) scenes.splice(k, 1);
      }
    };
    scenes.push(inst);
    inst.tick();
    return inst;
  }

  window.Atlas3D = {
    available: function () { return hasThree && !!document.createElement('canvas').getContext('webgl'); },
    reducedMotion: function () { return REDUCED; },
    mountHeroProtein: function (container, opts) {
      var el = (typeof container === 'string') ? document.getElementById(container) : container;
      if (!el) return null;
      return buildProteinScene(el, opts || {});
    },
    mountProtein: function (container, opts) {
      var el = (typeof container === 'string') ? document.getElementById(container) : container;
      if (!el) return null;
      return buildProteinScene(el, opts || {});
    },
    mountWindow: function (container, opts) {
      var el = (typeof container === 'string') ? document.getElementById(container) : container;
      if (!el) return null;
      return buildWindowScene(el, opts || {});
    }
  };
})();
