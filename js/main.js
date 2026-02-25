/* ============================================================
   main.js — App bootstrap & tab orchestration
   ============================================================ */

(function () {
  // Track which panels have been initialized
  const initialized = {
    karyotype: false,
    heatmap:   false,
    manhattan: false,
    circular:  false,
    import:    true,   // import panel is pure HTML — no D3 init needed
  };

  // ── Tab switching ─────────────────────────────────────────
  const tabBtns  = document.querySelectorAll(".tab-btn");
  const tabPanels = document.querySelectorAll(".tab-panel");

  tabBtns.forEach(btn => {
    btn.addEventListener("click", () => {
      const target = btn.dataset.tab;

      // Update active classes
      tabBtns.forEach(b => b.classList.toggle("active", b === btn));
      tabPanels.forEach(p => {
        p.classList.toggle("active", p.id === `tab-${target}`);
      });

      // Lazy-initialize the activated panel
      lazyInit(target);
    });
  });

  // ── Lazy initialization ───────────────────────────────────
  function lazyInit(tab) {
    if (initialized[tab]) return;
    initialized[tab] = true;

    switch (tab) {
      case "karyotype": KaryoViz.init();     break;
      case "heatmap":   HeatmapViz.init();   break;
      case "manhattan": ManhattanViz.init();  break;
      case "circular":  CircularViz.init();  break;
    }
  }

  // ── Initialize first tab immediately ─────────────────────
  lazyInit("karyotype");

  // ── Global resize handler ─────────────────────────────────
  let resizeTimer;
  window.addEventListener("resize", () => {
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(() => {
      // Redraw whichever panels are initialized
      const activePanel = document.querySelector(".tab-panel.active");
      if (!activePanel) return;
      const tabId = activePanel.id.replace("tab-","");
      switch (tabId) {
        case "import":
          break;   // no canvas to resize
        case "karyotype":
          d3.select("#karyotype-svg").selectAll("*").remove();
          KaryoViz.init();
          break;
        case "heatmap":
          HeatmapViz.init();
          break;
        case "manhattan":
          ManhattanViz.init();
          break;
        case "circular":
          CircularViz.init();
          break;
      }
    }, 250);
  });

  // ── Tooltip follow on all mouse moves ────────────────────
  // (individual charts manage their own tooltip show/hide,
  //  this just ensures the tooltip doesn't stick near edges)
  document.addEventListener("mousemove", (evt) => {
    const tip = document.getElementById("tooltip");
    if (!tip.classList.contains("visible")) return;
    const margin = 14;
    let x = evt.clientX + margin;
    let y = evt.clientY - 10;
    const rect = tip.getBoundingClientRect();
    if (x + rect.width  > window.innerWidth)  x = evt.clientX - rect.width  - margin;
    if (y + rect.height > window.innerHeight) y = evt.clientY - rect.height - margin;
    tip.style.left = x + "px";
    tip.style.top  = y + "px";
  });
})();
