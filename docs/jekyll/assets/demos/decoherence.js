/* A qubit precessing about z with relaxation time T1 and coherence time T2, decaying towards
   spin down. Closed form of the Bloch equations in density/lindblad.py. */
(function () {
  "use strict";
  var QM = window.QMDemo;
  var T_MAX = 20;

  /* start in the x-z plane at polar angle theta; equilibrium <sz> = -1 */
  function bloch(theta, omega, t1, t2, t) {
    var transverse = Math.sin(theta) * Math.exp(-t / t2);
    return [
      transverse * Math.cos(omega * t),
      transverse * Math.sin(omega * t),
      -1 + (Math.cos(theta) + 1) * Math.exp(-t / t1)
    ];
  }

  function purity(s) { return (1 + s[0] * s[0] + s[1] * s[1] + s[2] * s[2]) / 2; }

  function entropy(s) {
    var r = Math.min(Math.hypot(s[0], s[1], s[2]), 1);
    return [(1 + r) / 2, (1 - r) / 2].reduce(function (sum, p) {
      return p > 1e-15 ? sum - p * Math.log2(p) : sum;
    }, 0);
  }

  QM.decoherence = { bloch: bloch, purity: purity, entropy: entropy };

  QM.mount("decoherence", function (root) {
    var controls = QM.el("div", { class: "demo__controls" }, root);
    function slider(name, label, min, max, step, value, digits) {
      return QM.slider(controls, {
        name: name, label: label, min: min, max: max, step: step, value: value, digits: digits,
        onInput: update
      });
    }
    var angle = slider("angle", "Starting angle θ (degrees)", 0, 180, 1, 90, 0);
    var omega = slider("omega", "Precession ω", 0, 4, 0.05, 2, 2);
    var t1 = slider("t1", "Relaxation time T1", 0.5, 20, 0.1, 6, 1);
    var t2 = slider("t2", "Coherence time T2", 0.5, 20, 0.1, 4, 1);
    var time = slider("time", "Time t", 0, T_MAX, 0.05, 3, 2);
    var readout = QM.el("p", { class: "demo__readout", "aria-live": "polite" }, root);
    var s, theta, T2;

    function at(t) { return bloch(theta, omega.value, t1.value, T2, t); }

    function chart(label, ymin, ymax, ylabel, series) {
      var plot = QM.canvas(root, label, 0.45, 230, function (ctx, w, h, c) {
        var ax = QM.axes(ctx, w, h, c, {
          xmin: 0, xmax: T_MAX, ymin: ymin, ymax: ymax, xlabel: "t", ylabel: ylabel
        });
        plot.ax = ax;
        ax.clip();
        series(c).forEach(function (line) {
          QM.curve(ctx, ax, line.f, 0, T_MAX, line.colour, 1.8, line.dash);
        });
        QM.segment(ctx, ax.X(time.value), 0, ax.X(time.value), h, c.dim, 1, [3, 4]);
        ctx.restore();
      });
      QM.pointer(plot, {
        cursor: "crosshair",
        onPoint: function (p) {
          time.value = Math.max(0, Math.min(T_MAX, plot.ax.invX(p.x)));
          update();
        }
      });
      return plot;
    }

    var parts = chart("Bloch vector components against time", -1.1, 1.1, "<σ>", function (c) {
      return [
        { f: function (t) { return at(t)[0]; }, colour: c.accent },
        { f: function (t) { return at(t)[1]; }, colour: c.dim, dash: [2, 3] },
        { f: function (t) { return at(t)[2]; }, colour: c.second, dash: [6, 4] }
      ];
    });
    var mixed = chart("Purity and entropy against time", 0, 1.08, "value", function (c) {
      return [
        { f: function (t) { return purity(at(t)); }, colour: c.accent },
        { f: function (t) { return entropy(at(t)); }, colour: c.second, dash: [6, 4] }
      ];
    });

    parts.caption.textContent = "Solid: <σx>. Dotted: <σy>. Dashed: <σz>. Click or drag to " +
      "choose the time.";
    mixed.caption.textContent = "Solid: purity Tr ρ². Dashed: von Neumann entropy in bits. The " +
      "state becomes mixed and then pure again as it settles into spin down.";

    function update() {
      theta = angle.value * Math.PI / 180;
      /* physics requires T2 <= 2 T1 */
      t2.input.max = Math.min(20, 2 * t1.value);
      t2.value = Math.min(t2.value, 2 * t1.value);
      T2 = t2.value;
      s = at(time.value);
      readout.textContent = "Bloch vector (" +
        s.map(function (v) { return v.toFixed(3); }).join(", ") + "), coherence |ρ01| = " +
        (Math.hypot(s[0], s[1]) / 2).toFixed(4) + ", purity = " + purity(s).toFixed(4) +
        ", entropy = " + entropy(s).toFixed(4) + " bits.";
      parts.render();
      mixed.render();
    }
    update();
  });
})();
