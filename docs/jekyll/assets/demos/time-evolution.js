/* A Gaussian packet in the infinite well (L = 1, hbar = m = 1), expanded in the exact
   eigenstates, so each time is computed directly without time stepping. */
(function () {
  "use strict";
  var QM = window.QMDemo;
  var MODES = 120, STEPS = 600;
  var REVIVAL = 4 / Math.PI;

  /* c_n = integral of sin(n pi x) sqrt(2) psi0(x), with the state normalised afterwards */
  function coefficients(x0, p0, sigma) {
    var re = new Array(MODES).fill(0), im = new Array(MODES).fill(0);
    for (var j = 1; j < STEPS; j++) {
      var x = j / STEPS;
      var g = Math.exp(-(x - x0) * (x - x0) / (4 * sigma * sigma));
      var gr = g * Math.cos(p0 * x), gi = g * Math.sin(p0 * x);
      for (var n = 0; n < MODES; n++) {
        var s = Math.SQRT2 * Math.sin((n + 1) * Math.PI * x) / STEPS;
        re[n] += s * gr;
        im[n] += s * gi;
      }
    }
    var norm = 0;
    for (var m = 0; m < MODES; m++) norm += re[m] * re[m] + im[m] * im[m];
    var scale = 1 / Math.sqrt(norm);
    return {
      re: re.map(function (v) { return v * scale; }),
      im: im.map(function (v) { return v * scale; })
    };
  }

  /* |psi(x_j, t)|^2 on points x_j = j / points */
  function density(c, t, points) {
    var re = [], im = [];
    for (var n = 0; n < MODES; n++) {
      var phase = -(n + 1) * (n + 1) * Math.PI * Math.PI * t / 2;
      var cos = Math.cos(phase), sin = Math.sin(phase);
      re.push(c.re[n] * cos - c.im[n] * sin);
      im.push(c.re[n] * sin + c.im[n] * cos);
    }
    var out = [];
    for (var j = 0; j <= points; j++) {
      var a = 0, b = 0;
      for (var k = 0; k < MODES; k++) {
        var s = Math.SQRT2 * Math.sin((k + 1) * Math.PI * j / points);
        a += re[k] * s;
        b += im[k] * s;
      }
      out.push(a * a + b * b);
    }
    return out;
  }

  QM.packet = { coefficients: coefficients, density: density, revival: REVIVAL };

  QM.mount("time-evolution", function (root) {
    var controls = QM.el("div", { class: "demo__controls" }, root);
    function slider(name, label, min, max, step, value, digits, onInput) {
      return QM.slider(controls, {
        name: name, label: label, min: min, max: max, step: step, value: value, digits: digits,
        onInput: onInput
      });
    }
    var start = slider("start", "Starting position x0", 0.2, 0.8, 0.01, 0.3, 2, prepare);
    var momentum = slider("momentum", "Mean momentum p0", -80, 80, 1, 30, 0, prepare);
    var spread = slider("spread", "Initial width σ", 0.03, 0.1, 0.005, 0.05, 3, prepare);
    var time = slider("time", "Time t / T revival", 0, 1, 0.0005, 0, 4, function () {
      stop();
      show();
    });
    var buttons = QM.el("div", { class: "demo__buttons" }, root);
    var playButton = QM.button(buttons, "Play", function () { if (frame) stop(); else play(); });
    [["0", 0], ["T/4", 0.25], ["T/2", 0.5], ["T", 1]].forEach(function (item) {
      QM.button(buttons, "t = " + item[0], function () {
        stop();
        time.value = item[1];
        show();
      });
    });
    var readout = QM.el("p", { class: "demo__readout" }, root);
    var c0, initial, current, frame = 0, last = 0, clock = 0;

    var plot = QM.canvas(root, "Probability density of the wave packet", 0.55, 260,
      function (ctx, w, h, c) {
        var peak = Math.max.apply(null, initial);
        var ax = QM.axes(ctx, w, h, c, {
          xmin: 0, xmax: 1, ymin: 0, ymax: 1.15 * peak, xlabel: "x / L", ylabel: "|ψ|²"
        });
        ax.clip();
        function line(values, colour, width, dash) {
          var m = values.length - 1;
          QM.curve(ctx, ax, function (x) {
            var u = x * m, i = Math.min(Math.floor(u), m - 1);
            return values[i] + (u - i) * (values[i + 1] - values[i]);
          }, 0, 1, colour, width, dash);
        }
        line(initial, c.dim, 1, [3, 4]);
        line(current, c.accent, 2);
        ctx.restore();
      });

    plot.caption.textContent = "Solid: |ψ|² now. Dotted: at t = 0. The packet spreads and " +
      "interferes with itself, mirrors at half the revival time and returns at T = 4mL²/πħ.";

    function show() {
      current = density(c0, time.value * REVIVAL, 300);
      var norm = 0, mean = 0;
      current.forEach(function (v, j) {
        norm += v / 300;
        mean += v * j / 90000;
      });
      readout.textContent = "t = " + (time.value * REVIVAL).toFixed(4) + ", probability = " +
        norm.toFixed(5) + ", mean position = " + mean.toFixed(3) + ".";
      plot.render();
    }

    function prepare() {
      c0 = coefficients(start.value, momentum.value, spread.value);
      initial = density(c0, 0, 300);
      show();
    }

    function step(now) {
      var elapsed = last ? Math.min((now - last) / 1000, 0.1) : 0;
      last = now;
      clock = (clock + elapsed / 60) % 1;  /* one revival per minute */
      time.value = clock;
      show();
      frame = requestAnimationFrame(step);
    }

    function play() {
      last = 0;
      clock = time.value;
      playButton.textContent = "Pause";
      frame = requestAnimationFrame(step);
    }

    function stop() {
      if (frame) cancelAnimationFrame(frame);
      frame = 0;
      playButton.textContent = "Play";
    }

    prepare();
  });
})();
