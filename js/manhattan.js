/* ============================================================
   manhattan.js — GWAS Manhattan Plot with brush zoom
   ============================================================ */

const ManhattanViz = (() => {

  const MARGIN = { top: 30, right: 30, bottom: 80, left: 60 };
  const CHR_PALETTE = [
    "#3b82f6","#06b6d4","#8b5cf6","#ec4899","#14b8a6",
    "#f59e0b","#ef4444","#84cc16","#f97316","#a78bfa",
    "#22d3ee","#fb923c"
  ];

  let currentTrait = "height";
  let brushSelection = null;

  function init() {
    draw(currentTrait);
    document.getElementById("manhattan-trait").addEventListener("change", e => {
      currentTrait = e.target.value;
      brushSelection = null;
      draw(currentTrait);
    });
    document.getElementById("manhattan-reset-btn").addEventListener("click", () => {
      brushSelection = null;
      draw(currentTrait);
    });
  }

  function draw(trait) {
    const container = document.getElementById("manhattan-container");
    const W = container.clientWidth - 40;
    const H = 420;

    const data  = GWAS_TRAITS[trait];
    const snps  = data.snps;
    const chrOffsets = data.chrOffsets;
    const totalSize  = data.totalSize;

    const innerW = W - MARGIN.left - MARGIN.right;
    const innerH = H - MARGIN.top - MARGIN.bottom;

    const svgEl = d3.select("#manhattan-svg")
      .attr("viewBox", `0 0 ${W} ${H}`)
      .attr("height", H);
    svgEl.selectAll("*").remove();

    // Clip path
    const defs = svgEl.append("defs");
    defs.append("clipPath").attr("id","manhattan-clip")
      .append("rect").attr("width",innerW).attr("height",innerH);

    const svg = svgEl.append("g").attr("transform",`translate(${MARGIN.left},${MARGIN.top})`);

    // Determine x domain (full or brush)
    const xDomain = brushSelection
      ? [brushSelection[0], brushSelection[1]]
      : [0, totalSize];

    const xScale = d3.scaleLinear().domain(xDomain).range([0, innerW]);
    const yMax   = d3.max(snps, d => d.neg_log_p) * 1.08;
    const yScale = d3.scaleLinear().domain([0, yMax]).range([innerH, 0]);

    // Chromosome background bands
    CHROMOSOMES.forEach((chr, i) => {
      const x1 = xScale(chrOffsets[i]);
      const x2 = xScale(chrOffsets[i] + chr.size);
      if (x2 < 0 || x1 > innerW) return;
      if (i % 2 === 0) {
        svg.append("rect")
          .attr("x", Math.max(0, x1)).attr("y", 0)
          .attr("width", Math.min(innerW, x2) - Math.max(0, x1))
          .attr("height", innerH)
          .attr("fill","rgba(255,255,255,0.02)");
      }
    });

    // Significance threshold lines
    const GENOME_SIG  = -Math.log10(5e-8);   // ~7.3
    const SUGGESTIVE  = -Math.log10(1e-5);   // 5

    if (yScale(GENOME_SIG) > 0) {
      svg.append("line").attr("x1",0).attr("x2",innerW)
        .attr("y1",yScale(GENOME_SIG)).attr("y2",yScale(GENOME_SIG))
        .attr("stroke","#f43f5e").attr("stroke-dasharray","5,4").attr("stroke-width","1.5").attr("opacity","0.8");
      svg.append("text").attr("x",innerW+4).attr("y",yScale(GENOME_SIG)+4)
        .attr("fill","#f43f5e").attr("font-size","10px").text("GW sig");
    }
    if (yScale(SUGGESTIVE) > 0) {
      svg.append("line").attr("x1",0).attr("x2",innerW)
        .attr("y1",yScale(SUGGESTIVE)).attr("y2",yScale(SUGGESTIVE))
        .attr("stroke","#f59e0b").attr("stroke-dasharray","4,3").attr("stroke-width","1").attr("opacity","0.7");
    }

    // Points group with clip
    const pointsG = svg.append("g").attr("clip-path","url(#manhattan-clip)");

    // Filter to visible range for performance
    const visSnps = snps.filter(d => d.abs_pos >= xDomain[0] && d.abs_pos <= xDomain[1]);

    pointsG.selectAll("circle")
      .data(visSnps)
      .join("circle")
        .attr("cx", d => xScale(d.abs_pos))
        .attr("cy", d => yScale(d.neg_log_p))
        .attr("r",  d => d.significant ? 5 : d.suggestive ? 3.5 : 2)
        .attr("fill", d => {
          if (d.significant) return "#f43f5e";
          if (d.suggestive)  return "#f59e0b";
          return CHR_PALETTE[d.chrIdx % CHR_PALETTE.length];
        })
        .attr("opacity", d => d.significant ? 1 : d.suggestive ? 0.9 : 0.65)
        .style("cursor", d => (d.significant || d.suggestive) ? "pointer" : "default")
        .on("mousemove", (evt, d) => showTooltip(evt, d, trait))
        .on("mouseleave", hideTooltip);

    // Labels for genome-wide significant hits
    visSnps.filter(d => d.significant).forEach(d => {
      // Use real gene name if available, else find nearest
      let label = d.gene || null;
      if (!label) {
        const chrObj = CHROM_DATA.find(c => c.id === d.chr);
        if (chrObj && chrObj.genes.length > 0) {
          const near = chrObj.genes.reduce((best, g) =>
            Math.abs(g.start - d.pos) < Math.abs(best.start - d.pos) ? g : best,
            chrObj.genes[0]);
          if (near) label = near.name;
        }
        label = label || d.chr;
      }
      const cx = xScale(d.abs_pos);
      const cy = yScale(d.neg_log_p);
      svg.append("text")
        .attr("x", cx).attr("y", cy - 10)
        .attr("text-anchor","middle")
        .attr("fill","#f43f5e")
        .attr("font-size","10px")
        .attr("font-weight","700")
        .text(label);
    });

    // X Axis — chromosome ticks at midpoints
    const xAxis = svg.append("g").attr("transform",`translate(0,${innerH})`);
    xAxis.append("line").attr("x1",0).attr("x2",innerW).attr("stroke","#1e3350");
    CHROMOSOMES.forEach((chr, i) => {
      const midX = xScale(chrOffsets[i] + chr.size / 2);
      if (midX < 0 || midX > innerW) return;
      xAxis.append("text")
        .attr("x", midX).attr("y", 18)
        .attr("text-anchor","middle")
        .attr("fill","#7a9bc7")
        .attr("font-size","10px")
        .text(chr.name);
    });
    xAxis.append("text").attr("x", innerW/2).attr("y", 50)
      .attr("text-anchor","middle").attr("fill","#7a9bc7").attr("font-size","12px")
      .text("Chromosomal Position");

    // Y Axis
    const yAxis = d3.axisLeft(yScale).ticks(6).tickFormat(d => d.toFixed(0));
    svg.append("g").call(yAxis)
      .call(ax => ax.select(".domain").attr("stroke","#1e3350"))
      .call(ax => ax.selectAll(".tick line").attr("stroke","#1e3350"));
    svg.append("text")
      .attr("transform","rotate(-90)")
      .attr("x", -innerH/2).attr("y", -48)
      .attr("text-anchor","middle")
      .attr("fill","#7a9bc7")
      .attr("font-size","12px")
      .text("–log₁₀(p-value)");

    // Brush for zoom
    const brush = d3.brushX()
      .extent([[0,0],[innerW,innerH]])
      .on("end", (evt) => {
        if (!evt.selection) return;
        const [bx1, bx2] = evt.selection;
        brushSelection = [xScale.invert(bx1), xScale.invert(bx2)];
        svg.select(".brush").call(brush.clear);
        draw(trait);
      });
    svg.append("g").attr("class","brush")
      .call(brush)
      .call(g2 => g2.select(".overlay").style("cursor","crosshair"));
  }

  function showTooltip(evt, d, trait) {
    const chrObj = CHROM_DATA.find(c => c.id === d.chr);
    let nearestGene = d.gene || "—";
    if (!d.gene && chrObj && chrObj.genes.length > 0) {
      const near = chrObj.genes.reduce((best, g) =>
        Math.abs(g.start - d.pos) < Math.abs(best.start - d.pos) ? g : best,
        chrObj.genes[0]);
      if (near) nearestGene = near.name;
    }
    const pVal = Math.pow(10, -d.neg_log_p).toExponential(2);
    const rsLabel = d.snpId ? d.snpId : "—";
    const tip = document.getElementById("tooltip");
    tip.innerHTML = `
      <div class="tooltip-title">${d.significant ? "★ " : ""}${rsLabel}</div>
      <div class="tooltip-row"><span class="tooltip-key">Chromosome</span><span class="tooltip-val">${d.chr}</span></div>
      <div class="tooltip-row"><span class="tooltip-key">Position</span><span class="tooltip-val">${(d.pos/1e6).toFixed(3)} Mb</span></div>
      <div class="tooltip-row"><span class="tooltip-key">p-value</span><span class="tooltip-val">${pVal}</span></div>
      <div class="tooltip-row"><span class="tooltip-key">–log₁₀(p)</span><span class="tooltip-val">${d.neg_log_p.toFixed(2)}</span></div>
      <div class="tooltip-row"><span class="tooltip-key">Gene</span><span class="tooltip-val">${nearestGene}</span></div>
      <div class="tooltip-row"><span class="tooltip-key">Trait</span><span class="tooltip-val">${trait}</span></div>
    `;
    tip.classList.add("visible");
    tip.style.left = (evt.clientX + 14) + "px";
    tip.style.top  = (evt.clientY - 10) + "px";
  }

  function hideTooltip() {
    document.getElementById("tooltip").classList.remove("visible");
  }

  return { init };
})();
