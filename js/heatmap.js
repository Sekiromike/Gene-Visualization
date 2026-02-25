/* ============================================================
   heatmap.js — Gene Expression Heatmap
   ============================================================ */

const HeatmapViz = (() => {

  const MARGIN = { top: 80, right: 200, bottom: 140, left: 90 };

  function init() {
    draw();
    document.getElementById("heatmap-sort").addEventListener("change", draw);
    document.getElementById("heatmap-scale").addEventListener("change", draw);
  }

  function draw() {
    const container = document.getElementById("heatmap-container");
    const W = container.clientWidth - 40;

    const sortBy    = document.getElementById("heatmap-sort").value;
    const scaleType = document.getElementById("heatmap-scale").value;

    const sourceData = window.getExpressionData ? window.getExpressionData() : EXPRESSION_MATRIX;
    let genes = [...sourceData];
    if (sortBy === "gene")  genes.sort((a,b) => a.gene.localeCompare(b.gene));
    if (sortBy === "max")   genes.sort((a,b) => d3.max(Object.values(b.values)) - d3.max(Object.values(a.values)));

    const innerW = W - MARGIN.left - MARGIN.right;
    const rowHeight = genes.length > 50 ? 14 : 22;
    const innerH = genes.length * rowHeight;
    const totalH = innerH + MARGIN.top + MARGIN.bottom;

    const sourceTissues = window.getTissues ? window.getTissues() : TISSUES;
    const svgEl = d3.select("#heatmap-svg")
      .attr("viewBox", `0 0 ${W} ${totalH}`)
      .attr("height", totalH);
    svgEl.selectAll("*").remove();

    const g = svgEl.append("g").attr("transform", `translate(${MARGIN.left},${MARGIN.top})`);

    // Scales
    const xScale = d3.scaleBand().domain(sourceTissues).range([0, innerW]).padding(0.06);
    const yScale = d3.scaleBand().domain(genes.map(d => d.gene)).range([0, innerH]).padding(0.06);

    const allValues = genes.flatMap(gd => Object.values(gd.values));
    const maxVal = d3.max(allValues);

    const valueScale = scaleType === "log"
      ? d3.scaleSequentialLog(d3.interpolateInferno).domain([0.1, maxVal])
      : d3.scaleSequential(d3.interpolateInferno).domain([0, maxVal]);

    // Draw cells
    genes.forEach(gData => {
      sourceTissues.forEach(tissue => {
        const rawVal = gData.values[tissue];
        const val    = scaleType === "log" ? Math.max(0.1, rawVal) : rawVal;
        g.append("rect")
          .attr("x", xScale(tissue))
          .attr("y", yScale(gData.gene))
          .attr("width",  xScale.bandwidth())
          .attr("height", yScale.bandwidth())
          .attr("rx", "2")
          .attr("fill", valueScale(val))
          .style("transition", "opacity .2s")
          .on("mousemove", (evt) => showTooltip(evt, gData.gene, tissue, rawVal))
          .on("mouseleave", hideTooltip);
      });
    });

    // X Axis
    const xAxis = d3.axisTop(xScale).tickSize(0);
    g.append("g").attr("class","x-axis").call(xAxis)
      .call(ax => ax.select(".domain").remove())
      .selectAll("text")
        .attr("transform","rotate(-40)")
        .style("text-anchor","start")
        .attr("dx","4px")
        .attr("dy","-2px")
        .attr("fill","#7a9bc7")
        .attr("font-size","11px");

    // Y Axis
    const yAxis = d3.axisLeft(yScale).tickSize(0);
    g.append("g").attr("class","y-axis").call(yAxis)
      .call(ax => ax.select(".domain").remove())
      .selectAll("text")
        .attr("fill","#e2eaf8")
        .attr("font-size","11px")
        .attr("font-style", d => {
          const gObj = genes.find(x => x.gene === d);
          return gObj ? "italic" : "normal";
        });

    // Color legend
    const legendW = 160, legendH = 14;
    const legendX = innerW + 20;
    const legendY = 0;

    const legendScale = d3.scaleLinear().domain([0, legendW]).range([0, maxVal]);
    const lg = g.append("g").attr("transform", `translate(${legendX},${legendY})`);

    lg.append("text").attr("x",0).attr("y",-6).attr("fill","#7a9bc7").attr("font-size","11px").text("Expression (TPM)");

    // Gradient rect
    const defs = svgEl.append("defs");
    const gradId = "heatmap-grad";
    const grad = defs.append("linearGradient").attr("id", gradId);
    d3.range(0, 1.01, 0.1).forEach(t => {
      grad.append("stop").attr("offset", `${t*100}%`)
        .attr("stop-color", valueScale(t * maxVal));
    });

    lg.append("rect")
      .attr("width", legendW).attr("height", legendH)
      .attr("fill", `url(#${gradId})`).attr("rx","3");

    const lgAxis = d3.axisBottom(d3.scaleLinear().domain([0, maxVal]).range([0, legendW]))
      .ticks(4).tickSize(3);
    lg.append("g").attr("transform",`translate(0,${legendH})`).call(lgAxis)
      .select(".domain").remove();
    lg.selectAll(".tick text").attr("fill","#7a9bc7").attr("font-size","10px");

    // Tissue annotations (highlight high expression per tissue)
    sourceTissues.forEach(tissue => {
      const maxGene = genes.reduce((best, gd) =>
        gd.values[tissue] > (best ? best.values[tissue] : 0) ? gd : best, null);
      if (maxGene) {
        g.append("rect")
          .attr("x", xScale(tissue) - 1)
          .attr("y", yScale(maxGene.gene) - 1)
          .attr("width",  xScale.bandwidth() + 2)
          .attr("height", yScale.bandwidth() + 2)
          .attr("fill","none")
          .attr("stroke","#00d4aa")
          .attr("stroke-width","1.5")
          .attr("rx","3")
          .attr("opacity","0.7");
      }
    });
  }

  function showTooltip(evt, gene, tissue, val) {
    const tip = document.getElementById("tooltip");
    tip.innerHTML = `
      <div class="tooltip-title">${gene}</div>
      <div class="tooltip-row"><span class="tooltip-key">Tissue</span><span class="tooltip-val">${tissue}</span></div>
      <div class="tooltip-row"><span class="tooltip-key">Expression</span><span class="tooltip-val">${val.toFixed(2)} TPM</span></div>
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
