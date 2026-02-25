/* ============================================================
   circular.js — Circular Genome Chord Diagram
   ============================================================ */

const CircularViz = (() => {

  const COLORS = [
    "#3b82f6","#06b6d4","#8b5cf6","#ec4899","#14b8a6",
    "#f59e0b","#ef4444","#84cc16","#f97316","#a78bfa",
    "#22d3ee","#fb923c","#e879f9","#4ade80","#60a5fa","#f472b6"
  ];

  let animTimeout = null;

  function init() {
    const data = (window.userDataStore && window.userDataStore.interactions)
      ? window.userDataStore.interactions
      : CHORD_DATA;
    draw(data, true);

    document.getElementById("circular-reset-btn").addEventListener("click", () => {
      if (window.userDataStore && window.userDataStore.interactions) {
        draw(window.userDataStore.interactions, true);
      } else {
        draw(generateChordData(Math.floor(Math.random() * 99999)), true);
      }
    });
  }

  function draw(data, animate) {
    if (animTimeout) clearTimeout(animTimeout);

    const container = document.getElementById("circular-container");
    const W = container.clientWidth - 40;
    const H = Math.min(W, 700);
    const cx = W / 2, cy = H / 2;
    const outerR = Math.min(cx, cy) - 60;
    const innerR = outerR - 24;

    const svgEl = d3.select("#circular-svg")
      .attr("viewBox", `0 0 ${W} ${H}`)
      .attr("height", H);
    svgEl.selectAll("*").remove();

    const svg = svgEl.append("g").attr("transform", `translate(${cx},${cy})`);

    // D3 chord layout
    const chordLayout = d3.chord()
      .padAngle(0.05)
      .sortSubgroups(d3.descending)
      (data.matrix);

    const arc  = d3.arc().innerRadius(innerR).outerRadius(outerR);
    const ribbon = d3.ribbon().radius(innerR - 2);

    // ── Ribbons (drawn first, behind arcs) ───────────────────
    const ribbonG = svg.append("g").attr("class","ribbons");
    const paths = ribbonG.selectAll("path")
      .data(chordLayout)
      .join("path")
        .attr("d", ribbon)
        .attr("fill", d => COLORS[d.source.index % COLORS.length])
        .attr("opacity", 0)
        .attr("stroke","none")
        .on("mouseover", function(evt, d) {
          highlightChord(d, ribbonG, groupG);
          showRibbonTooltip(evt, d, data.labels);
        })
        .on("mousemove", (evt) => moveTooltip(evt))
        .on("mouseout", () => {
          resetHighlight(ribbonG, groupG);
          hideTooltip();
        });

    if (animate) {
      paths.transition().duration(600).delay((d,i) => i * 18)
        .attr("opacity", 0.55);
    } else {
      paths.attr("opacity", 0.55);
    }

    // ── Arc Groups ───────────────────────────────────────────
    const groupG = svg.append("g").attr("class","groups");
    const groups = groupG.selectAll("g")
      .data(chordLayout.groups)
      .join("g");

    // Arc path
    groups.append("path")
      .attr("d", arc)
      .attr("fill", d => COLORS[d.index % COLORS.length])
      .attr("stroke", d => d3.color(COLORS[d.index % COLORS.length]).darker(0.5))
      .attr("stroke-width","1")
      .attr("opacity", animate ? 0 : 1)
      .on("mouseover", function(evt, d) {
        highlightGroup(d.index, ribbonG, groupG);
        showGroupTooltip(evt, d, data);
      })
      .on("mousemove", (evt) => moveTooltip(evt))
      .on("mouseout", () => {
        resetHighlight(ribbonG, groupG);
        hideTooltip();
      })
      .transition().duration(500).delay((d,i) => i * 30)
      .attr("opacity", 1);

    // Tick marks on arcs
    groups.each(function(d) {
      const g = d3.select(this);
      const angSpan = d.endAngle - d.startAngle;
      const NTICKS  = Math.ceil(angSpan * 6);
      const ticks   = d3.range(NTICKS).map(i => ({
        angle: d.startAngle + (i / (NTICKS - 1 || 1)) * angSpan,
      }));
      g.selectAll(".tick").data(ticks).join("line")
        .attr("class","tick")
        .attr("x1", t => Math.cos(t.angle - Math.PI/2) * (outerR + 2))
        .attr("y1", t => Math.sin(t.angle - Math.PI/2) * (outerR + 2))
        .attr("x2", t => Math.cos(t.angle - Math.PI/2) * (outerR + 7))
        .attr("y2", t => Math.sin(t.angle - Math.PI/2) * (outerR + 7))
        .attr("stroke", COLORS[d.index % COLORS.length])
        .attr("stroke-width","1")
        .attr("opacity","0.5");
    });

    // Labels
    groups.append("text")
      .each(function(d) { d.angle = (d.startAngle + d.endAngle) / 2; })
      .attr("transform", d => {
        const angle = d.angle - Math.PI / 2;
        const r     = outerR + 18;
        return `translate(${Math.cos(angle)*r}, ${Math.sin(angle)*r}) rotate(${d.angle * 180/Math.PI})`;
      })
      .attr("text-anchor","middle")
      .attr("dominant-baseline","central")
      .attr("fill","#e2eaf8")
      .attr("font-size","11px")
      .attr("font-weight","700")
      .text(d => `chr${data.labels[d.index]}`);

    // Center label
    svg.append("text").attr("text-anchor","middle").attr("y","-1.2em")
      .attr("fill","#00d4aa").attr("font-size","14px").attr("font-weight","700")
      .text("Chromosomal");
    svg.append("text").attr("text-anchor","middle").attr("y","0.2em")
      .attr("fill","#00d4aa").attr("font-size","14px").attr("font-weight","700")
      .text("Interactions");
    svg.append("text").attr("text-anchor","middle").attr("y","1.8em")
      .attr("fill","#3d5a7a").attr("font-size","10px")
      .text("Hover to explore");

    // Animated pulsing highlight on a random chord
    if (animate && document.getElementById("circular-animate").checked) {
      let idx = 0;
      function pulse() {
        ribbonG.selectAll("path")
          .attr("opacity", (d, i) => i === idx ? 0.9 : 0.45);
        idx = (idx + 1) % chordLayout.length;
        animTimeout = setTimeout(pulse, 600);
      }
      animTimeout = setTimeout(pulse, 1200);
    }
  }

  function highlightChord(d, ribbonG, groupG) {
    ribbonG.selectAll("path")
      .attr("opacity", p =>
        (p.source.index === d.source.index && p.target.index === d.target.index) ? 0.9 : 0.1);
    groupG.selectAll("path")
      .attr("opacity", p =>
        (p.index === d.source.index || p.index === d.target.index) ? 1 : 0.3);
  }

  function highlightGroup(idx, ribbonG, groupG) {
    ribbonG.selectAll("path")
      .attr("opacity", d =>
        (d.source.index === idx || d.target.index === idx) ? 0.85 : 0.08);
    groupG.selectAll("path")
      .attr("opacity", d => (d.index === idx) ? 1 : 0.3);
  }

  function resetHighlight(ribbonG, groupG) {
    ribbonG.selectAll("path").attr("opacity", 0.55);
    groupG.selectAll("path").attr("opacity", 1);
  }

  function showRibbonTooltip(evt, d, labels) {
    const srcLabel = labels[d.source.index];
    const tgtLabel = labels[d.target.index];
    const val = d.source.value;
    const tip = document.getElementById("tooltip");
    tip.innerHTML = `
      <div class="tooltip-title">Chromosomal Interaction</div>
      <div class="tooltip-row"><span class="tooltip-key">From</span><span class="tooltip-val">chr${srcLabel}</span></div>
      <div class="tooltip-row"><span class="tooltip-key">To</span><span class="tooltip-val">chr${tgtLabel}</span></div>
      <div class="tooltip-row"><span class="tooltip-key">Events</span><span class="tooltip-val">${val}</span></div>
      <div class="tooltip-row"><span class="tooltip-key">Type</span><span class="tooltip-val">Gene fusion / SV</span></div>
    `;
    tip.classList.add("visible");
    moveTooltip(evt);
  }

  function showGroupTooltip(evt, d, data) {
    const label = data.labels[d.index];
    const total = data.matrix[d.index].reduce((a, b) => a + b, 0);
    const partners = data.matrix[d.index].filter(v => v > 0).length;
    const tip = document.getElementById("tooltip");
    tip.innerHTML = `
      <div class="tooltip-title">Chromosome ${label}</div>
      <div class="tooltip-row"><span class="tooltip-key">Total events</span><span class="tooltip-val">${total}</span></div>
      <div class="tooltip-row"><span class="tooltip-key">Partner chrs</span><span class="tooltip-val">${partners}</span></div>
    `;
    tip.classList.add("visible");
    moveTooltip(evt);
  }

  function moveTooltip(evt) {
    const tip = document.getElementById("tooltip");
    tip.style.left = (evt.clientX + 14) + "px";
    tip.style.top  = (evt.clientY - 10) + "px";
  }

  function hideTooltip() {
    document.getElementById("tooltip").classList.remove("visible");
  }

  return { init };
})();
