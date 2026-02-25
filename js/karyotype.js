/* ============================================================
   karyotype.js — Chromosome Ideogram Browser
   ============================================================ */

const KaryoViz = (() => {

  let svg, width, height;
  const MARGIN = { top: 30, right: 20, bottom: 10, left: 40 };
  const CHR_WIDTH = 22;
  const SPACING   = 10;

  // Arrange 24 chromosomes in 2 rows of 12
  const ROW1 = CHROM_DATA.slice(0,12);   // chr1-12
  const ROW2 = CHROM_DATA.slice(12,24);  // chr13-Y

  function init() {
    const container = document.getElementById("karyotype-container");
    const W = container.clientWidth - 40;
    width   = W;
    height  = 540;

    svg = d3.select("#karyotype-svg")
      .attr("viewBox", `0 0 ${width} ${height}`)
      .attr("height", height);

    // Background grid lines
    const gridG = svg.append("g").attr("class","grid");
    gridG.append("text")
      .attr("x", width / 2).attr("y", 18)
      .attr("text-anchor","middle")
      .attr("fill","#3d5a7a").attr("font-size","12px")
      .text("Click any chromosome to zoom in • Hover for details");

    drawKaryotype();
    setupResetButton();
  }

  function longestChrSize() {
    return d3.max(CHROM_DATA, d => d.size);
  }

  function drawKaryotype() {
    const maxSize = longestChrSize();
    const rowH    = (height - MARGIN.top - MARGIN.bottom) / 2;
    const slots   = Math.max(ROW1.length, ROW2.length);
    const slotW   = (width - MARGIN.left - MARGIN.right) / slots;

    // Scale: bp → pixels (based on longest chromosome)
    const bpPerPx = maxSize / (rowH - 50);

    function drawRow(chrs, rowY) {
      chrs.forEach((chr, i) => {
        const xCenter = MARGIN.left + i * slotW + slotW / 2;
        const chrH    = chr.size / bpPerPx;
        const xLeft   = xCenter - CHR_WIDTH / 2;
        const yTop    = rowY + 30;

        const g = svg.append("g")
          .attr("class","chr-group")
          .attr("data-chr", chr.id)
          .style("cursor","pointer")
          .on("click", () => showDetail(chr))
          .on("mousemove", (evt) => showTooltip(evt, chr))
          .on("mouseleave", hideTooltip);

        // Chromosome label
        g.append("text")
          .attr("x", xCenter).attr("y", yTop - 8)
          .attr("text-anchor","middle")
          .attr("fill","#7a9bc7")
          .attr("font-size","11px")
          .attr("font-weight","600")
          .text(chr.name);

        // Chromosome body (clipping rect shape)
        const defs = svg.append("defs");
        const clipId = `clip-${chr.id}`;
        const rx = CHR_WIDTH / 2;
        defs.append("clipPath").attr("id", clipId)
          .append("rect")
            .attr("x", xLeft).attr("y", yTop)
            .attr("width", CHR_WIDTH).attr("height", chrH)
            .attr("rx", rx).attr("ry", rx);

        // Base chromosome outline
        g.append("rect")
          .attr("class","chr-body")
          .attr("x", xLeft).attr("y", yTop)
          .attr("width", CHR_WIDTH).attr("height", chrH)
          .attr("rx", rx).attr("ry", rx)
          .attr("fill","#1e3350")
          .attr("stroke","#2d4a6e")
          .attr("stroke-width","1");

        // Draw bands (clipped)
        const bandG = g.append("g").attr("clip-path", `url(#${clipId})`);
        chr.bands.forEach(band => {
          const bY = yTop + (band.start / chr.size) * chrH;
          const bH = ((band.end - band.start) / chr.size) * chrH;
          bandG.append("rect")
            .attr("x", xLeft).attr("y", bY)
            .attr("width", CHR_WIDTH).attr("height", Math.max(1, bH))
            .attr("class", `band-${band.stain}`);
        });

        // Centromere constriction overlay
        const cenStart = chr.centromere[0];
        const cenEnd   = chr.centromere[1];
        const cenY1 = yTop + (cenStart / chr.size) * chrH;
        const cenY2 = yTop + (cenEnd   / chr.size) * chrH;
        g.append("rect")
          .attr("x", xLeft - 2).attr("y", cenY1)
          .attr("width", CHR_WIDTH + 4).attr("height", cenY2 - cenY1)
          .attr("fill","rgba(180,40,40,0.55)")
          .attr("rx","2");

        // Gene density spark dots
        const density = chr.genes.length;
        if (density > 0) {
          const step = Math.max(1, Math.floor(density / 8));
          chr.genes.filter((_, idx) => idx % step === 0).forEach(gene => {
            const gy = yTop + (gene.start / chr.size) * chrH;
            g.append("circle")
              .attr("cx", xLeft + CHR_WIDTH + 5)
              .attr("cy", gy)
              .attr("r","1.5")
              .attr("fill","#00d4aa")
              .attr("opacity","0.6");
          });
        }

        // Gene count badge
        g.append("text")
          .attr("x", xCenter).attr("y", yTop + chrH + 14)
          .attr("text-anchor","middle")
          .attr("fill","#3d5a7a")
          .attr("font-size","9px")
          .text(`${chr.genes.length}g`);
      });
    }

    drawRow(ROW1, MARGIN.top);
    drawRow(ROW2, MARGIN.top + (height - MARGIN.top - MARGIN.bottom) / 2);

    // Row labels
    svg.append("text").attr("x",5).attr("y", MARGIN.top + 50)
      .attr("fill","#3d5a7a").attr("font-size","10px").text("1–12");
    svg.append("text").attr("x",5).attr("y", MARGIN.top + (height - MARGIN.top - MARGIN.bottom) / 2 + 50)
      .attr("fill","#3d5a7a").attr("font-size","10px").text("13–Y");
  }

  function showDetail(chr) {
    const panel = document.getElementById("chromosome-detail");
    const title = document.getElementById("detail-title");
    title.textContent = `Chromosome ${chr.name}  (${(chr.size/1e6).toFixed(1)} Mb · ${chr.genes.length} genes)`;
    panel.classList.remove("hidden");

    drawDetailView(chr);
    drawGeneChips(chr);

    // Scroll to detail
    panel.scrollIntoView({ behavior:"smooth", block:"nearest" });
  }

  function drawDetailView(chr) {
    const container = document.getElementById("chromosome-detail");
    const W  = container.clientWidth - 40;
    const H  = 90;
    const svg2 = d3.select("#detail-svg")
      .attr("viewBox", `0 0 ${W} ${H}`)
      .attr("height", H);
    svg2.selectAll("*").remove();

    const xScale = d3.scaleLinear().domain([0, chr.size]).range([40, W - 20]);

    // Axis
    const axis = d3.axisBottom(xScale)
      .ticks(8)
      .tickFormat(d => `${(d/1e6).toFixed(0)}Mb`);
    svg2.append("g").attr("transform",`translate(0,70)`).call(axis)
      .attr("color","#3d5a7a");

    // Bands
    const chrH = 24, chrY = 20;
    const clipId = "detail-clip";
    const defs = svg2.append("defs");
    defs.append("clipPath").attr("id", clipId)
      .append("rect").attr("x",40).attr("y",chrY).attr("width",W-60).attr("height",chrH).attr("rx",10).attr("ry",10);

    svg2.append("rect").attr("x",40).attr("y",chrY).attr("width",W-60).attr("height",chrH)
      .attr("rx",10).attr("ry",10).attr("fill","#1e3350").attr("stroke","#2d4a6e");

    const bandG = svg2.append("g").attr("clip-path",`url(#${clipId})`);
    chr.bands.forEach(band => {
      bandG.append("rect")
        .attr("x", xScale(band.start)).attr("y", chrY)
        .attr("width", Math.max(1, xScale(band.end) - xScale(band.start)))
        .attr("height", chrH)
        .attr("class", `band-${band.stain}`);
    });

    // Centromere
    svg2.append("rect")
      .attr("x", xScale(chr.centromere[0])).attr("y", chrY)
      .attr("width", xScale(chr.centromere[1]) - xScale(chr.centromere[0]))
      .attr("height", chrH)
      .attr("fill","rgba(180,40,40,0.6)").attr("rx","2");

    // Gene ticks
    chr.genes.forEach(gene => {
      svg2.append("line")
        .attr("x1", xScale(gene.start)).attr("x2", xScale(gene.start))
        .attr("y1", chrY + chrH + 4).attr("y2", chrY + chrH + 10)
        .attr("stroke","#00d4aa").attr("stroke-width","1").attr("opacity","0.7");
    });

    // Chromosome label
    svg2.append("text").attr("x",0).attr("y",chrY+14).attr("fill","#7a9bc7").attr("font-size","11px").attr("font-weight","bold").text(`chr${chr.name}`);
  }

  function drawGeneChips(chr) {
    const list = document.getElementById("gene-list");
    list.innerHTML = "";
    const shown = chr.genes.slice(0, 60);
    shown.forEach(gene => {
      const chip = document.createElement("span");
      chip.className = "gene-chip";
      chip.textContent = gene.name;
      chip.title = `${gene.chr}: ${(gene.start/1e6).toFixed(2)}–${(gene.end/1e6).toFixed(2)} Mb (${gene.strand})`;
      list.appendChild(chip);
    });
    if (chr.genes.length > 60) {
      const more = document.createElement("span");
      more.className = "gene-chip";
      more.style.color = "#7a9bc7";
      more.textContent = `+${chr.genes.length - 60} more…`;
      list.appendChild(more);
    }
  }

  function showTooltip(evt, chr) {
    const tip = document.getElementById("tooltip");
    tip.innerHTML = `
      <div class="tooltip-title">Chromosome ${chr.name}</div>
      <div class="tooltip-row"><span class="tooltip-key">Size</span><span class="tooltip-val">${(chr.size/1e6).toFixed(1)} Mb</span></div>
      <div class="tooltip-row"><span class="tooltip-key">Genes</span><span class="tooltip-val">${chr.genes.length}</span></div>
      <div class="tooltip-row"><span class="tooltip-key">Centromere</span><span class="tooltip-val">${(chr.centromere[0]/1e6).toFixed(1)}–${(chr.centromere[1]/1e6).toFixed(1)} Mb</span></div>
    `;
    tip.classList.add("visible");
    moveTooltip(evt);
  }

  function moveTooltip(evt) {
    const tip = document.getElementById("tooltip");
    const x = evt.clientX + 14, y = evt.clientY - 10;
    tip.style.left = x + "px";
    tip.style.top  = y + "px";
  }

  function hideTooltip() {
    document.getElementById("tooltip").classList.remove("visible");
  }

  function setupResetButton() {
    document.getElementById("kary-reset-btn").addEventListener("click", () => {
      document.getElementById("chromosome-detail").classList.add("hidden");
    });
    document.getElementById("detail-close").addEventListener("click", () => {
      document.getElementById("chromosome-detail").classList.add("hidden");
    });
  }

  return { init };
})();
