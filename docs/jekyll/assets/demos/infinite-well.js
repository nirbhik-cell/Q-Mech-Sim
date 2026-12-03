/* Infinite square well, L = 1, hbar = m = 1: the exact eigenstates next to those of the
   three point finite difference matrix. Same formulas as systems/infinite_well.py. */
(function () {
  "use strict";
  var QM = window.QMDemo;

  function psi(n, x) { return Math.SQRT2 * Math.sin(n * Math.PI * x); }
  function energy(n) { return n * n * Math.PI * Math.PI / 2; }
  /* eigenvalue of the finite difference matrix with N interior points */
  function discreteEnergy(n, N) {
    var h = 1 / (N + 1);
    return (1 - Math.cos(n * Math.PI * h)) / (h * h);
  }

  QM.infiniteWell = { psi: psi, energy: energy, discreteEnergy: discreteEnergy };

  QM.mount("infinite-well", function (root) {
    var controls = QM.el("div", { class: "demo__controls" }, root);
    var level = QM.slider(controls, {
      name: "level", label: "Quantum number n", min: 1, max: 30, step: 1, value: 3, digits: 0,
      onInput: update
    });
    var points = QM.slider(controls, {
      name: "points", label: "Grid points N", min: 5, max: 200, step: 1, value: 30, digits: 0,
      onInput: update
    });
    var toggles = QM.el("div", { class: "demo__toggles" }, controls);
    var label = QM.el("label", {}, toggles);
    var density = QM.el("input", { type: "checkbox", name: "density" }, label);
    label.appendChild(document.createTextNode(" show |ψ|² instead of ψ"));
    density.addEventListener("change", update);
    var readout = QM.el("p", { class: "demo__readout", "aria-live": "polite" }, root);
    var n, N;

    var wave = QM.canvas(root, "Exact wavefunction and grid values", 0.5, 240,
      function (ctx, w, h, c) {
        var square = density.checked;
        var f = function (x) { return square ? psi(n, x) * psi(n, x) : psi(n, x); };
        var ax = QM.axes(ctx, w, h, c, {
          xmin: 0, xmax: 1, ymin: square ? 0 : -1.7, ymax: square ? 2.4 : 1.7,
          xlabel: "x / L", ylabel: square ? "|ψ|²" : "ψ"
        });
        ax.clip();
        if (!square) QM.segment(ctx, ax.X(0), ax.Y(0), ax.X(1), ax.Y(0), c.line);
        QM.curve(ctx, ax, f, 0, 1, c.accent, 2);
        ctx.fillStyle = c.second;
        for (var j = 1; j <= N; j++) {
          var x = j / (N + 1);
          ctx.beginPath();
          ctx.arc(ax.X(x), ax.Y(f(x)), N > 80 ? 1.6 : 2.8, 0, 2 * Math.PI);
          ctx.fill();
        }
        ctx.restore();
      });

    var levels = QM.canvas(root, "Exact and finite difference energies against n", 0.5, 240,
      function (ctx, w, h, c) {
        var last = Math.min(30, N);
        var ax = QM.axes(ctx, w, h, c, {
          xmin: 0, xmax: 31, ymin: 0, ymax: 1.08 * energy(last), xlabel: "n", ylabel: "energy"
        });
        ax.clip();
        QM.curve(ctx, ax, energy, 0, last, c.accent, 1.5);
        for (var k = 1; k <= last; k++) {
          ctx.beginPath();
          ctx.arc(ax.X(k), ax.Y(discreteEnergy(k, N)), k === n ? 5.5 : 2.8, 0, 2 * Math.PI);
          ctx.fillStyle = c.second;
          ctx.fill();
        }
        ctx.restore();
      });

    wave.caption.textContent = "Solid: the exact state. Dots: the same state on the grid. With " +
      "few points a high state is poorly resolved.";
    levels.caption.textContent = "Solid: exact energies. Dots: finite difference energies, which " +
      "fall below as n grows.";

    function update() {
      N = points.value;
      level.input.max = Math.min(30, N);
      level.value = Math.min(level.value, N);
      n = level.value;
      var exact = energy(n), grid = discreteEnergy(n, N);
      readout.textContent = "Exact E = " + exact.toFixed(3) + ", on the grid E = " +
        grid.toFixed(3) + ", relative error " + (100 * (exact - grid) / exact).toFixed(3) +
        "%. Nodes inside the well: " + (n - 1) + ".";
      wave.render();
      levels.render();
    }
    update();
  });
})();
