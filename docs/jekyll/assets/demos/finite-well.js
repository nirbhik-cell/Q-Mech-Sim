/* Finite square well, V = -V0 for |x| < a and 0 outside. Same matching conditions as
   quantum_mechanics/systems/finite_well.py, with hbar = m = 1. */
(function () {
  "use strict";
  var QM = window.QMDemo;

  function bisect(f, lo, hi) {
    var flo = f(lo);
    for (var i = 0; i < 80; i++) {
      var mid = 0.5 * (lo + hi), fmid = f(mid);
      if ((fmid > 0) === (flo > 0)) { lo = mid; flo = fmid; }
      else hi = mid;
    }
    return 0.5 * (lo + hi);
  }

  /* All bound states, lowest first. */
  function solve(a, V0) {
    var z0 = a * Math.sqrt(2 * V0);
    var w = function (z) { return Math.sqrt(Math.max(z0 * z0 - z * z, 0)); };
    var even = function (z) { return z * Math.sin(z) - w(z) * Math.cos(z); };
    var odd = function (z) { return z * Math.cos(z) + w(z) * Math.sin(z); };
    var count = Math.max(1, Math.ceil(2 * z0 / Math.PI));
    var states = [];
    for (var j = 0; j < count; j++) {
      var isEven = j % 2 === 0;
      var lo = j * Math.PI / 2;
      var z = bisect(isEven ? even : odd, lo, Math.min(lo + Math.PI / 2, z0));
      var k = z / a, kappa = w(z) / a;
      var s = Math.sin(z), c = Math.cos(z);
      var edge = isEven ? c : s;
      var inside = isEven ? a + Math.sin(2 * z) / (2 * k) : a - Math.sin(2 * z) / (2 * k);
      var outside = edge * edge / kappa;
      states.push({
        n: j + 1, even: isEven, z: z, k: k, kappa: kappa, edge: edge,
        energy: z * z / (2 * a * a) - V0,
        norm: Math.sqrt(inside + outside),
        outside: outside / (inside + outside)
      });
    }
    return { z0: z0, states: states };
  }

  function psi(state, a, x) {
    var r = Math.abs(x);
    var value;
    if (r <= a) value = state.even ? Math.cos(state.k * x) : Math.sin(state.k * x);
    else {
      value = state.edge * Math.exp(-state.kappa * (r - a));
      if (!state.even && x < 0) value = -value;
    }
    return value / state.norm;
  }

  QM.finiteWell = { solve: solve, psi: psi };

  QM.mount("finite-well", function (root) {
    var controls = QM.el("div", { class: "demo__controls" }, root);
    var depth = QM.slider(controls, {
      name: "depth", label: "Depth V0", min: 0.5, max: 60, step: 0.5, value: 12, digits: 1,
      onInput: update
    });
    var half = QM.slider(controls, {
      name: "half-width", label: "Half width a", min: 0.25, max: 2, step: 0.05, value: 1,
      digits: 2, onInput: update
    });
    var pick = QM.slider(controls, {
      name: "state", label: "State n", min: 1, max: 14, step: 1, value: 1, digits: 0,
      onInput: update
    });
    var readout = QM.el("p", { class: "demo__readout", "aria-live": "polite" }, root);
    var sol, a, V0, state, wellAxes, graphAxes;

    function choose(distance) {
      var best = sol.states.reduce(function (p, q) { return distance(q) < distance(p) ? q : p; });
      pick.value = best.n;
      update();
    }

    var wellPlot = QM.canvas(root, "Potential well, energy levels and the chosen wavefunction",
      0.55, 250, function (ctx, w, h, c) {
        var X = 3 * a;
        var ax = QM.axes(ctx, w, h, c, {
          xmin: -X, xmax: X, ymin: -1.1 * V0, ymax: 0.3 * V0, xlabel: "x", ylabel: "energy"
        });
        wellAxes = ax;
        ax.clip();
        [[-X, 0, -a, 0], [-a, 0, -a, -V0], [-a, -V0, a, -V0], [a, -V0, a, 0], [a, 0, X, 0]]
          .forEach(function (s) {
            QM.segment(ctx, ax.X(s[0]), ax.Y(s[1]), ax.X(s[2]), ax.Y(s[3]), c.text, 1.5);
          });
        sol.states.forEach(function (s) {
          var chosen = s === state;
          QM.segment(ctx, ax.X(-X), ax.Y(s.energy), ax.X(X), ax.Y(s.energy),
            chosen ? c.accent : c.dim, 1, chosen ? [] : [3, 4]);
        });
        /* psi is drawn about its own energy level; its height is not in energy units */
        var scale = 0.2 * V0 * Math.sqrt(a);
        QM.curve(ctx, ax, function (x) { return state.energy + scale * psi(state, a, x); },
          -X, X, c.accent, 2);
        ctx.restore();
      });

    var graph = QM.canvas(root, "Graphical solution of the matching conditions", 0.55, 250,
      function (ctx, w, h, c) {
        var zmax = 1.12 * sol.z0;
        var ymax = 1.12 * sol.z0;
        var ax = QM.axes(ctx, w, h, c, {
          xmin: 0, xmax: zmax, ymin: 0, ymax: ymax, xlabel: "z = ka", ylabel: "kappa a"
        });
        graphAxes = ax;
        ax.clip();
        function branch(f) {
          return function (z) {
            var y = f(z);
            return y >= 0 && y < 3 * ymax ? y : NaN;
          };
        }
        QM.curve(ctx, ax, branch(function (z) { return z * Math.tan(z); }), 0, zmax, c.accent);
        QM.curve(ctx, ax, branch(function (z) { return -z / Math.tan(z); }), 1e-6, zmax,
          c.second, 1.5, [6, 4]);
        QM.curve(ctx, ax, function (z) {
          return z <= sol.z0 ? Math.sqrt(sol.z0 * sol.z0 - z * z) : NaN;
        }, 0, sol.z0, c.text);
        sol.states.forEach(function (s) {
          ctx.beginPath();
          ctx.arc(ax.X(s.z), ax.Y(s.kappa * a), s === state ? 5.5 : 3.5, 0, 2 * Math.PI);
          ctx.fillStyle = s.even ? c.accent : c.second;
          ctx.fill();
        });
        ctx.restore();
      });

    wellPlot.caption.textContent = "Bound levels and the wavefunction of the chosen state, " +
      "drawn about its energy. The part outside the walls is the leak into the forbidden region. " +
      "Click a level to choose it.";
    graph.caption.textContent = "Allowed states sit where the circle z² + (κa)² = z0² crosses " +
      "z tan z (even, solid) or −z cot z (odd, dashed). Click a crossing to choose that state.";

    QM.pointer(wellPlot, {
      onPoint: function (p) {
        choose(function (s) { return Math.abs(wellAxes.Y(s.energy) - p.y); });
      }
    });
    QM.pointer(graph, {
      onPoint: function (p) {
        choose(function (s) {
          return Math.hypot(graphAxes.X(s.z) - p.x, graphAxes.Y(s.kappa * a) - p.y);
        });
      }
    });

    function update() {
      a = half.value;
      V0 = depth.value;
      sol = solve(a, V0);
      pick.input.max = sol.states.length;
      pick.value = Math.min(pick.value, sol.states.length);
      state = sol.states[pick.value - 1];
      readout.textContent = "z0 = " + sol.z0.toFixed(3) + ", bound states: " + sol.states.length +
        ". State n = " + state.n + " (" + (state.even ? "even" : "odd") + "): E = " +
        state.energy.toFixed(4) + ", probability outside the well = " +
        (100 * state.outside).toFixed(2) + "%, decay length 1/κ = " +
        (1 / state.kappa).toFixed(3) + ".";
      wellPlot.render();
      graph.render();
    }
    update();
  });
})();
