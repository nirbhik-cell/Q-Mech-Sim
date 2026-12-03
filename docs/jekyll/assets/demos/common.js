/* Shared pieces for the interactive demos: controls, canvases and axes. No libraries.
   All demos use units with hbar = m = 1. */
(function () {
  "use strict";
  var QM = (window.QMDemo = window.QMDemo || {});

  QM.el = function (tag, attrs, parent) {
    var node = document.createElement(tag);
    for (var key in attrs || {}) {
      if (key === "text") node.textContent = attrs[key];
      else node.setAttribute(key, attrs[key]);
    }
    if (parent) parent.appendChild(node);
    return node;
  };

  /* A labelled slider. Returns an object with the current value in .value */
  QM.slider = function (parent, opts) {
    var label = QM.el("label", { class: "demo__control" }, parent);
    var head = QM.el("span", {}, label);
    QM.el("span", { text: opts.label }, head);
    var out = QM.el("output", {}, head);
    var input = QM.el("input", {
      type: "range", min: opts.min, max: opts.max, step: opts.step, name: opts.name
    }, label);
    input.value = opts.value;
    var api = {
      input: input,
      get value() { return Number(input.value); },
      set value(v) { input.value = v; show(); }
    };
    function show() { out.textContent = Number(input.value).toFixed(opts.digits); }
    input.addEventListener("input", function () { show(); opts.onInput(); });
    show();
    return api;
  };

  QM.button = function (parent, text, onClick) {
    var button = QM.el("button", { type: "button", class: "demo__button", text: text }, parent);
    button.addEventListener("click", onClick);
    return button;
  };

  QM.colours = function () {
    var style = getComputedStyle(document.documentElement);
    function get(name, fallback) { return style.getPropertyValue(name).trim() || fallback; }
    var dark = document.documentElement.dataset.theme !== "light";
    return {
      text: get("--text", dark ? "#e7ecea" : "#15191a"),
      dim: get("--text-dim", dark ? "#8b9592" : "#5b6360"),
      line: get("--line", dark ? "#24302d" : "#d8d3c4"),
      accent: get("--accent", dark ? "#3dff8a" : "#0e9f4f"),
      second: dark ? "#ffb454" : "#a85b00",
      font: "11px " + get("--font-mono", "monospace")
    };
  };

  var plots = [];

  /* A canvas that fills its container. draw(ctx, width, height, colours) */
  QM.canvas = function (parent, label, aspect, minHeight, draw) {
    var figure = QM.el("figure", { class: "demo__plot" }, parent);
    var canvas = QM.el("canvas", { role: "img", "aria-label": label }, figure);
    var caption = QM.el("figcaption", {}, figure);
    function render() {
      var width = figure.clientWidth;
      if (!width) return;
      var height = Math.max(minHeight, Math.round(width * aspect));
      var ratio = window.devicePixelRatio || 1;
      canvas.width = Math.round(width * ratio);
      canvas.height = Math.round(height * ratio);
      canvas.style.height = height + "px";
      var ctx = canvas.getContext("2d");
      ctx.setTransform(ratio, 0, 0, ratio, 0, 0);
      var c = QM.colours();
      ctx.font = c.font;
      draw(ctx, width, height, c);
    }
    var plot = { render: render, caption: caption, canvas: canvas };
    plots.push(plot);
    if (window.ResizeObserver) new ResizeObserver(render).observe(figure);
    return plot;
  };

  QM.redraw = function () { plots.forEach(function (p) { p.render(); }); };

  new MutationObserver(QM.redraw).observe(document.documentElement, {
    attributes: true, attributeFilter: ["data-theme"]
  });
  window.addEventListener("resize", QM.redraw);
  if (document.fonts) document.fonts.ready.then(QM.redraw);

  /* Pointer position on a plot in CSS pixels: onPoint on a press, and while dragging
     (or just hovering with a mouse, if hover is set). onDrag receives the movement. */
  QM.pointer = function (plot, o) {
    var canvas = plot.canvas, last = null;
    canvas.style.touchAction = o.onDrag ? "none" : "pan-y";
    canvas.style.cursor = o.cursor || "pointer";
    function at(e) {
      var box = canvas.getBoundingClientRect();
      return { x: e.clientX - box.left, y: e.clientY - box.top };
    }
    canvas.addEventListener("pointerdown", function (e) {
      last = at(e);
      if (canvas.setPointerCapture) canvas.setPointerCapture(e.pointerId);
      if (o.onPoint) o.onPoint(last);
    });
    canvas.addEventListener("pointermove", function (e) {
      var now = at(e);
      if (last) {
        if (o.onDrag) o.onDrag(now.x - last.x, now.y - last.y);
        else if (o.onPoint) o.onPoint(now);
        last = now;
      } else if (o.hover && e.pointerType === "mouse") o.onPoint(now);
    });
    ["pointerup", "pointercancel"].forEach(function (type) {
      canvas.addEventListener(type, function () { last = null; });
    });
  };

  function ticks(lo, hi, count) {
    var raw = (hi - lo) / count;
    var mag = Math.pow(10, Math.floor(Math.log10(raw)));
    var step = [1, 2, 5, 10].map(function (k) { return k * mag; })
      .filter(function (s) { return s >= raw; })[0];
    var out = [];
    for (var v = Math.ceil(lo / step) * step; v <= hi + step * 1e-6; v += step) {
      out.push(Math.abs(v) < step * 1e-6 ? 0 : v);
    }
    return out;
  }

  /* Draw a framed pair of axes and return the data-to-pixel maps. */
  QM.axes = function (ctx, w, h, c, o) {
    var left = 40, right = 10, top = 20, bottom = 32;
    var X = function (x) { return left + (x - o.xmin) / (o.xmax - o.xmin) * (w - left - right); };
    var Y = function (y) { return h - bottom - (y - o.ymin) / (o.ymax - o.ymin) * (h - top - bottom); };
    ctx.clearRect(0, 0, w, h);
    ctx.strokeStyle = c.line;
    ctx.lineWidth = 1;
    ctx.strokeRect(left, top, w - left - right, h - top - bottom);
    ctx.fillStyle = c.dim;
    var count = w < 380 ? 4 : 7;
    ctx.textAlign = "center";
    ctx.textBaseline = "top";
    ticks(o.xmin, o.xmax, count).forEach(function (v) {
      ctx.fillText(String(+v.toFixed(3)), X(v), h - bottom + 5);
    });
    ctx.textAlign = "right";
    ctx.textBaseline = "middle";
    ticks(o.ymin, o.ymax, 5).forEach(function (v) {
      ctx.fillText(String(+v.toFixed(3)), left - 5, Y(v));
    });
    ctx.textBaseline = "alphabetic";
    ctx.textAlign = "right";
    ctx.fillText(o.xlabel, w - right, h - 4);
    ctx.textAlign = "left";
    ctx.fillText(o.ylabel, 4, 12);
    return {
      X: X,
      Y: Y,
      invX: function (px) { return o.xmin + (px - left) / (w - left - right) * (o.xmax - o.xmin); },
      clip: function () {
        ctx.save();
        ctx.beginPath();
        ctx.rect(left, top, w - left - right, h - top - bottom);
        ctx.clip();
      }
    };
  };

  /* Polyline through (x, f(x)); a non-finite value breaks the line. */
  QM.curve = function (ctx, ax, f, xmin, xmax, colour, width, dash) {
    var n = 800, pen = false;
    ctx.beginPath();
    for (var i = 0; i <= n; i++) {
      var x = xmin + (xmax - xmin) * i / n;
      var y = f(x);
      if (!isFinite(y)) { pen = false; continue; }
      if (pen) ctx.lineTo(ax.X(x), ax.Y(y));
      else ctx.moveTo(ax.X(x), ax.Y(y));
      pen = true;
    }
    ctx.strokeStyle = colour;
    ctx.lineWidth = width || 1.5;
    ctx.setLineDash(dash || []);
    ctx.stroke();
    ctx.setLineDash([]);
  };

  QM.segment = function (ctx, x1, y1, x2, y2, colour, width, dash) {
    ctx.beginPath();
    ctx.moveTo(x1, y1);
    ctx.lineTo(x2, y2);
    ctx.strokeStyle = colour;
    ctx.lineWidth = width || 1;
    ctx.setLineDash(dash || []);
    ctx.stroke();
    ctx.setLineDash([]);
  };
})();

/* Each demo file registers itself here; it is built if the page has a matching container. */
window.QMDemo.mount = function (name, build) {
  var root = document.querySelector('[data-demo="' + name + '"]');
  if (root) {
    root.textContent = "";
    build(root);
  }
};
