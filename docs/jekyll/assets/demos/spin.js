/* A driven spin 1/2 in the rotating frame, H = (hbar/2)(Delta sz + w1 sx), starting spin up.
   Same convention as quantum_mechanics/spin/dynamics.py: ds/dt = omega x s. */
(function () {
  "use strict";
  var QM = window.QMDemo;
  var T_MAX = 40;

  /* Rodrigues rotation of (0, 0, 1) about (w1, 0, delta). */
  function bloch(delta, w1, t) {
    var W = Math.hypot(delta, w1);
    if (W === 0) return [0, 0, 1];
    var kx = w1 / W, kz = delta / W;
    var c = Math.cos(W * t), s = Math.sin(W * t);
    return [kx * kz * (1 - c), -kx * s, c + kz * kz * (1 - c)];
  }

  function rabiProbability(t, delta, w1) {
    var W = Math.hypot(delta, w1);
    if (W === 0) return 0;
    var half = Math.sin(W * t / 2);
    return (w1 / W) * (w1 / W) * half * half;
  }

  QM.spin = { bloch: bloch, rabiProbability: rabiProbability };

  QM.mount("spin", function (root) {
    var controls = QM.el("div", { class: "demo__controls" }, root);
    var detuning = QM.slider(controls, {
      name: "detuning", label: "Detuning Δ", min: -3, max: 3, step: 0.05, value: 0, digits: 2,
      onInput: reset
    });
    var coupling = QM.slider(controls, {
      name: "coupling", label: "Drive strength ω1", min: 0, max: 3, step: 0.05, value: 1,
      digits: 2, onInput: reset
    });
    var time = QM.slider(controls, {
      name: "time", label: "Time t", min: 0, max: T_MAX, step: 0.01, value: 1.2, digits: 2,
      onInput: function () { stop(); reset(); }
    });
    var buttons = QM.el("div", { class: "demo__buttons" }, root);
    var playButton = QM.button(buttons, "Play", function () { if (frame) stop(); else play(); });
    QM.button(buttons, "Measure Sz 100 times", measure);
    QM.button(buttons, "Clear counts", reset);
    var readout = QM.el("p", { class: "demo__readout" }, root);
    var counts = QM.el("p", { class: "demo__readout", "aria-live": "polite" }, root);
    var shots = 0, downs = 0, frame = 0, last = 0;
    var VIEW = { azimuth: 0.5, tilt: 0.35 };
    var azimuth = VIEW.azimuth, tilt = VIEW.tilt;
    var traceAxes;
    QM.button(buttons, "Reset view", function () { turn(VIEW.azimuth - azimuth, VIEW.tilt - tilt); });
    var pair = QM.el("div", { class: "demo__pair" }, root);

    var sphere = QM.canvas(pair, "Bloch sphere with the spin vector and the rotation axis", 1, 260,
      function (ctx, w, h, c) {
        var R = 0.38 * Math.min(w, h), cx = w / 2, cy = h / 2;
        function project(v) {
          var right = -v[0] * Math.sin(azimuth) + v[1] * Math.cos(azimuth);
          var depth = v[0] * Math.cos(azimuth) + v[1] * Math.sin(azimuth);
          var up = v[2] * Math.cos(tilt) - depth * Math.sin(tilt);
          return [cx + R * right, cy - R * up];
        }
        /* positive on the half of the sphere facing the viewer */
        function nearness(v) {
          return (v[0] * Math.cos(azimuth) + v[1] * Math.sin(azimuth)) * Math.cos(tilt) +
            v[2] * Math.sin(tilt);
        }
        /* lines behind the centre are drawn faint, to give depth */
        function path(points, colour, width, dash) {
          [false, true].forEach(function (front) {
            ctx.beginPath();
            var pen = false;
            for (var i = 1; i < points.length; i++) {
              var a = points[i - 1], b = points[i];
              var isFront = nearness(a) + nearness(b) >= -1e-9;
              if (isFront !== front) { pen = false; continue; }
              var p = project(a), q = project(b);
              if (!pen) ctx.moveTo(p[0], p[1]);
              ctx.lineTo(q[0], q[1]);
              pen = true;
            }
            ctx.globalAlpha = front ? 1 : 0.35;
            ctx.strokeStyle = colour;
            ctx.lineWidth = width || 1;
            ctx.setLineDash(dash || []);
            ctx.stroke();
          });
          ctx.globalAlpha = 1;
          ctx.setLineDash([]);
        }
        function label(text, v) {
          var q = project(v);
          ctx.fillStyle = c.dim;
          ctx.textAlign = "center";
          ctx.textBaseline = "middle";
          ctx.fillText(text, q[0], q[1]);
        }
        var d = detuning.value, w1 = coupling.value, t = time.value;
        ctx.clearRect(0, 0, w, h);
        ctx.beginPath();
        ctx.arc(cx, cy, R, 0, 2 * Math.PI);
        ctx.strokeStyle = c.line;
        ctx.stroke();
        var equator = [], orbit = [];
        var W = Math.hypot(d, w1);
        for (var i = 0; i <= 120; i++) {
          var u = 2 * Math.PI * i / 120;
          equator.push([Math.cos(u), Math.sin(u), 0]);
          if (W > 0) orbit.push(bloch(d, w1, u / W));
        }
        path(equator, c.line);
        path([[0, 0, 0], [1.1, 0, 0]], c.line);
        path([[0, 0, 0], [0, 1.1, 0]], c.line);
        path([[0, 0, -1], [0, 0, 1]], c.line);
        label("x", [1.25, 0, 0]);
        label("y", [0, 1.22, 0]);
        label("up", [0, 0, 1.2]);
        label("down", [0, 0, -1.2]);
        if (W > 0) {
          path(orbit, c.dim, 1, [3, 4]);
          path([[0, 0, 0], [w1 / W, 0, d / W]], c.second, 2, [6, 4]);
        }
        var s = bloch(d, w1, t);
        path([[0, 0, 0], s], c.accent, 3);
        var tip = project(s);
        ctx.beginPath();
        ctx.arc(tip[0], tip[1], 5, 0, 2 * Math.PI);
        ctx.fillStyle = c.accent;
        ctx.fill();
      });

    var trace = QM.canvas(pair, "Probability of measuring spin down against time", 1, 260,
      function (ctx, w, h, c) {
        var d = detuning.value, w1 = coupling.value, t = time.value;
        var ax = QM.axes(ctx, w, h, c, {
          xmin: 0, xmax: T_MAX, ymin: 0, ymax: 1.05, xlabel: "t", ylabel: "P(down)"
        });
        traceAxes = ax;
        ax.clip();
        QM.curve(ctx, ax, function (x) { return rabiProbability(x, d, w1); }, 0, T_MAX, c.accent);
        QM.segment(ctx, ax.X(t), 0, ax.X(t), h, c.dim, 1, [3, 4]);
        ctx.beginPath();
        ctx.arc(ax.X(t), ax.Y(rabiProbability(t, d, w1)), 4.5, 0, 2 * Math.PI);
        ctx.fillStyle = c.accent;
        ctx.fill();
        if (shots) {
          ctx.beginPath();
          ctx.arc(ax.X(t), ax.Y(downs / shots), 6, 0, 2 * Math.PI);
          ctx.strokeStyle = c.second;
          ctx.lineWidth = 2;
          ctx.stroke();
        }
        ctx.restore();
      });

    sphere.caption.textContent = "Rotating frame. The spin (solid) turns about the effective " +
      "field (ω1, 0, Δ), shown dashed. Drag, or use the arrow keys, to rotate the view.";
    trace.caption.textContent = "The Rabi curve. The open ring is the fraction of spin down " +
      "outcomes from the measurements. Click or drag on the curve to set the time.";

    function turn(da, dt) {
      azimuth += da;
      tilt = Math.max(-1.5, Math.min(1.5, tilt + dt));
      sphere.canvas.dataset.view = azimuth.toFixed(3) + "," + tilt.toFixed(3);
      sphere.render();
    }
    QM.pointer(sphere, {
      cursor: "grab",
      onDrag: function (dx, dy) { turn(-dx * 0.01, dy * 0.01); }
    });
    sphere.canvas.tabIndex = 0;
    sphere.canvas.addEventListener("keydown", function (e) {
      var move = {
        ArrowLeft: [-0.1, 0], ArrowRight: [0.1, 0], ArrowUp: [0, 0.1], ArrowDown: [0, -0.1]
      }[e.key];
      if (!move) return;
      e.preventDefault();
      turn(move[0], move[1]);
    });
    QM.pointer(trace, {
      cursor: "crosshair",
      onPoint: function (p) {
        stop();
        time.value = Math.max(0, Math.min(T_MAX, traceAxes.invX(p.x)));
        reset();
      }
    });

    function show() {
      var d = detuning.value, w1 = coupling.value, t = time.value;
      var s = bloch(d, w1, t);
      readout.textContent = "Rabi frequency Ω = " + Math.hypot(d, w1).toFixed(3) +
        ", P(down) = " + rabiProbability(t, d, w1).toFixed(4) + ", Bloch vector (" +
        s.map(function (v) { return v.toFixed(3); }).join(", ") + ").";
      counts.textContent = shots
        ? "Measured: " + (shots - downs) + " up, " + downs + " down (fraction down " +
          (downs / shots).toFixed(3) + " from " + shots + " shots)."
        : "No measurements yet. Each shot prepares spin up, drives it for time t and measures.";
      sphere.render();
      trace.render();
    }

    function reset() {
      shots = 0;
      downs = 0;
      show();
    }

    function measure() {
      stop();
      var p = rabiProbability(time.value, detuning.value, coupling.value);
      for (var i = 0; i < 100; i++) if (Math.random() < p) downs++;
      shots += 100;
      show();
    }

    function step(now) {
      var elapsed = last ? Math.min((now - last) / 1000, 0.1) : 0;
      last = now;
      time.value = (time.value + 1.5 * elapsed) % T_MAX;
      show();
      frame = requestAnimationFrame(step);
    }

    function play() {
      shots = 0;
      downs = 0;
      last = 0;
      playButton.textContent = "Pause";
      frame = requestAnimationFrame(step);
    }

    function stop() {
      if (frame) cancelAnimationFrame(frame);
      frame = 0;
      playButton.textContent = "Play";
    }

    reset();
  });
})();
