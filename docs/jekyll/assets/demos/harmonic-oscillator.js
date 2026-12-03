/* Harmonic oscillator eigenstates with hbar = m = omega = 1. Same recurrence as
   quantum_mechanics/systems/harmonic_oscillator.py. */
(function () {
  "use strict";
  var QM = window.QMDemo;

  function psi(n, x) {
    var previous = 0;
    var current = Math.pow(Math.PI, -0.25) * Math.exp(-x * x / 2);
    for (var k = 0; k < n; k++) {
      var next = Math.sqrt(2 / (k + 1)) * x * current - Math.sqrt(k / (k + 1)) * previous;
      previous = current;
      current = next;
    }
    return current;
  }

  function turningPoint(n) { return Math.sqrt(2 * n + 1); }

  function classicalDensity(n, x) {
    var A = turningPoint(n);
    return Math.abs(x) < A ? 1 / (Math.PI * Math.sqrt(A * A - x * x)) : NaN;
  }

  /* Probability of |x| beyond the classical turning points, by Simpson's rule. */
  function forbiddenProbability(n) {
    var lo = turningPoint(n), hi = lo + 8, steps = 2000;
    var h = (hi - lo) / steps, sum = 0;
    for (var i = 0; i <= steps; i++) {
      var weight = i === 0 || i === steps ? 1 : (i % 2 ? 4 : 2);
      var value = psi(n, lo + i * h);
      sum += weight * value * value;
    }
    return 2 * sum * h / 3;
  }

  QM.oscillator = {
    psi: psi, turningPoint: turningPoint, classicalDensity: classicalDensity,
    forbiddenProbability: forbiddenProbability
  };

  QM.mount("harmonic-oscillator", function (root) {
    var controls = QM.el("div", { class: "demo__controls" }, root);
    var level = QM.slider(controls, {
      name: "level", label: "Quantum number n", min: 0, max: 40, step: 1, value: 3, digits: 0,
      onInput: update
    });
    var toggles = QM.el("div", { class: "demo__toggles" }, controls);
    function checkbox(name, text, checked) {
      var label = QM.el("label", {}, toggles);
      var input = QM.el("input", { type: "checkbox", name: name }, label);
      input.checked = checked;
      input.addEventListener("change", update);
      label.appendChild(document.createTextNode(" " + text));
      return input;
    }
    var classical = checkbox("classical", "classical density", true);
    var amplitude = checkbox("amplitude", "show ψ instead of |ψ|²", false);
    var readout = QM.el("p", { class: "demo__readout", "aria-live": "polite" }, root);
    var n, axes, probe = null;

    var plot = QM.canvas(root, "Oscillator probability density and classical density", 0.6, 270,
      function (ctx, w, h, c) {
        var A = turningPoint(n);
        var X = Math.max(A + 2.5, 4);
        var signed = amplitude.checked;
        var peak = 0;
        for (var i = 0; i <= 800; i++) {
          var v = psi(n, -X + 2 * X * i / 800);
          peak = Math.max(peak, signed ? Math.abs(v) : v * v);
        }
        var ax = QM.axes(ctx, w, h, c, {
          xmin: -X, xmax: X, ymin: signed ? -1.2 * peak : 0, ymax: 1.25 * peak,
          xlabel: "x", ylabel: signed ? "ψ" : "|ψ|²"
        });
        axes = ax;
        ax.clip();
        [-A, A].forEach(function (t) {
          QM.segment(ctx, ax.X(t), 0, ax.X(t), h, c.dim, 1, [3, 4]);
        });
        if (signed) QM.segment(ctx, ax.X(-X), ax.Y(0), ax.X(X), ax.Y(0), c.line);
        if (classical.checked && !signed) {
          QM.curve(ctx, ax, function (x) { return classicalDensity(n, x); }, -X, X, c.second,
            1.5, [6, 4]);
        }
        QM.curve(ctx, ax, function (x) {
          var value = psi(n, x);
          return signed ? value : value * value;
        }, -X, X, c.accent, 2);
        if (probe !== null && Math.abs(probe) <= X) {
          var at = psi(n, probe);
          var y = signed ? at : at * at;
          QM.segment(ctx, ax.X(probe), 0, ax.X(probe), h, c.text);
          ctx.beginPath();
          ctx.arc(ax.X(probe), ax.Y(y), 4.5, 0, 2 * Math.PI);
          ctx.fillStyle = c.text;
          ctx.fill();
        }
        ctx.restore();
        if (probe !== null && Math.abs(probe) <= X) {
          var value = psi(n, probe);
          ctx.fillStyle = c.text;
          ctx.textAlign = "right";
          ctx.fillText("x = " + probe.toFixed(2) + (signed ? "  ψ = " + value.toFixed(4)
            : "  |ψ|² = " + (value * value).toFixed(4)), w - 10, 12);
        }
      });

    plot.caption.textContent = "Solid: the quantum state. Dashed curve: the time averaged " +
      "density of a classical oscillator with the same energy. Dotted lines: its turning points. " +
      "Point at the plot to read values.";

    QM.pointer(plot, {
      cursor: "crosshair", hover: true,
      onPoint: function (p) { probe = axes.invX(p.x); plot.render(); }
    });

    function update() {
      n = level.value;
      classical.disabled = amplitude.checked;
      readout.textContent = "E = " + (n + 0.5).toFixed(1) + " ħω, turning points ±" +
        turningPoint(n).toFixed(3) + ", probability beyond them = " +
        (100 * forbiddenProbability(n)).toFixed(2) + "%, Δx Δp = " + (n + 0.5).toFixed(1) +
        " ħ, nodes: " + n + ".";
      plot.render();
    }
    update();
  });
})();
