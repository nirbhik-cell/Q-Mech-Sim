/* Equal square barriers, hbar = m = 1. The wave is integrated exactly, layer by layer,
   backwards from a purely outgoing wave on the right. Checked against
   scattering/transfer_matrix.py. */
(function () {
  "use strict";
  var QM = window.QMDemo;

  function layers(count, height, width, gap) {
    var out = [];
    for (var i = 0; i < count; i++) {
      out.push({ d: width, V: height });
      if (i < count - 1) out.push({ d: gap, V: 0 });
    }
    return out;
  }

  /* Carry (psi, psi') a distance d to the left through a region of constant V.
     psi is complex, stored as [re, im, re', im']. */
  function back(state, E, V, d) {
    var q2 = 2 * (E - V), C, S, q = Math.sqrt(Math.abs(q2));
    if (q < 1e-7) { C = 1; S = d; }
    else if (q2 > 0) { C = Math.cos(q * d); S = Math.sin(q * d) / q; }
    else { C = Math.cosh(q * d); S = Math.sinh(q * d) / q; }
    return [
      state[0] * C - state[2] * S, state[1] * C - state[3] * S,
      state[0] * q2 * S + state[2] * C, state[1] * q2 * S + state[3] * C
    ];
  }

  function solve(E, stack) {
    var k = Math.sqrt(2 * E);
    var state = [1, 0, 0, k];
    var edges = [state];
    for (var i = stack.length - 1; i >= 0; i--) {
      state = back(state, E, stack[i].V, stack[i].d);
      edges.unshift(state);
    }
    /* psi = A e^{ikx} + B e^{-ikx} on the left */
    var A = [(state[0] + state[3] / k) / 2, (state[1] - state[2] / k) / 2];
    var B = [(state[0] - state[3] / k) / 2, (state[1] + state[2] / k) / 2];
    var A2 = A[0] * A[0] + A[1] * A[1];
    return {
      k: k, A2: A2, left: state, edges: edges,
      T: 1 / A2,
      R: (B[0] * B[0] + B[1] * B[1]) / A2
    };
  }

  QM.tunnelling = { layers: layers, solve: solve };

  QM.mount("tunnelling", function (root) {
    var controls = QM.el("div", { class: "demo__controls" }, root);
    function slider(name, label, min, max, step, value, digits) {
      return QM.slider(controls, {
        name: name, label: label, min: min, max: max, step: step, value: value, digits: digits,
        onInput: update
      });
    }
    var count = slider("barriers", "Number of barriers", 1, 6, 1, 2, 0);
    var height = slider("height", "Height V0", 0.5, 10, 0.1, 4, 1);
    var width = slider("width", "Barrier width", 0.1, 2, 0.05, 0.6, 2);
    var gap = slider("gap", "Gap between barriers", 0.2, 3, 0.05, 1.5, 2);
    var energy = slider("energy", "Energy E / V0", 0.01, 3, 0.005, 0.5, 3);
    var readout = QM.el("p", { class: "demo__readout", "aria-live": "polite" }, root);
    var stack, result, E, tAxes;

    var spectrum = QM.canvas(root, "Transmission probability against energy", 0.5, 240,
      function (ctx, w, h, c) {
        var ax = QM.axes(ctx, w, h, c, {
          xmin: 0, xmax: 3, ymin: 0, ymax: 1.05, xlabel: "E / V0", ylabel: "T"
        });
        tAxes = ax;
        ax.clip();
        var V0 = height.value;
        QM.curve(ctx, ax, function (r) { return r > 0 ? solve(r * V0, stack).T : 0; }, 0, 3,
          c.accent, 1.8);
        QM.segment(ctx, ax.X(1), 0, ax.X(1), h, c.line, 1, [3, 4]);
        QM.segment(ctx, ax.X(energy.value), 0, ax.X(energy.value), h, c.dim, 1, [3, 4]);
        ctx.beginPath();
        ctx.arc(ax.X(energy.value), ax.Y(result.T), 4.5, 0, 2 * Math.PI);
        ctx.fillStyle = c.accent;
        ctx.fill();
        ctx.restore();
      });

    var wave = QM.canvas(root, "Probability density across the barriers", 0.45, 230,
      function (ctx, w, h, c) {
        var total = stack.reduce(function (s, l) { return s + l.d; }, 0);
        var pad = Math.max(2, 0.4 * total);
        /* density for unit incident amplitude */
        function density(x) {
          var s;
          if (x < 0) s = back(result.left, E, 0, -x);
          else if (x >= total) s = [1, 0];
          else {
            var start = 0, i = 0;
            while (x >= start + stack[i].d) { start += stack[i].d; i++; }
            s = back(result.edges[i + 1], E, stack[i].V, start + stack[i].d - x);
          }
          return (s[0] * s[0] + s[1] * s[1]) / result.A2;
        }
        var peak = 1;
        for (var j = 0; j <= 600; j++) {
          peak = Math.max(peak, density(-pad + (total + 2 * pad) * j / 600));
        }
        var ax = QM.axes(ctx, w, h, c, {
          xmin: -pad, xmax: total + pad, ymin: 0, ymax: 1.1 * peak, xlabel: "x", ylabel: "|ψ|²"
        });
        ax.clip();
        var x = 0;
        stack.forEach(function (layer) {
          if (layer.V > 0) {
            ctx.globalAlpha = 0.18;
            ctx.fillStyle = c.second;
            ctx.fillRect(ax.X(x), 0, ax.X(x + layer.d) - ax.X(x), ax.Y(0));
            ctx.globalAlpha = 1;
          }
          x += layer.d;
        });
        QM.curve(ctx, ax, density, -pad, total + pad, c.accent, 1.8);
        ctx.restore();
      });

    spectrum.caption.textContent = "Transmission against energy. With two or more barriers, sharp " +
      "peaks appear below the barrier top. Click or drag to choose the energy.";
    wave.caption.textContent = "A wave of unit amplitude arrives from the left. Shaded: the " +
      "barriers. Ripples on the left come from interference with the reflected wave.";

    QM.pointer(spectrum, {
      cursor: "crosshair",
      onPoint: function (p) {
        energy.value = Math.max(0.01, Math.min(3, tAxes.invX(p.x)));
        update();
      }
    });

    function update() {
      gap.input.disabled = count.value === 1;
      stack = layers(count.value, height.value, width.value, gap.value);
      E = energy.value * height.value;
      result = solve(E, stack);
      readout.textContent = "E = " + E.toFixed(3) + ", T = " + result.T.toPrecision(4) +
        ", R = " + result.R.toPrecision(4) + ", T + R = " + (result.T + result.R).toFixed(6) + ".";
      spectrum.render();
      wave.render();
    }
    update();
  });
})();
