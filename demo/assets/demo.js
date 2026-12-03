"use strict";

const canvas = document.getElementById("chart");
const context = canvas.getContext("2d");
const tooltip = document.getElementById("tooltip");
const viewMode = document.getElementById("viewMode");
const ellSlice = document.getElementById("ellSlice");
const kIndex = document.getElementById("kIndex");
const kIndexLabel = document.getElementById("kIndexLabel");
const resetZoom = document.getElementById("resetZoom");
const chartTitle = document.getElementById("chartTitle");
const chartDescription = document.getElementById("chartDescription");
const chartStatus = document.getElementById("chartStatus");
const chartPanel = document.getElementById("chartPanel");
const referencePanel = document.getElementById("referencePanel");
const referenceSelect = document.getElementById("referenceSelect");
const referenceImage = document.getElementById("referenceImage");
const margin = { top: 18, right: 24, bottom: 58, left: 80 };

let data;
let plot = null;
let zoom = { x0: 0, x1: 1, y0: 0, y1: 1 };
let pointer = null;
let dragStart = null;

const number = (value, digits = 4) => Number(value).toLocaleString("it-IT", {
  maximumSignificantDigits: digits
});
const scientific = value => Number(value).toExponential(3).replace(".", ",");

function resizeCanvas() {
  const rect = canvas.getBoundingClientRect();
  const ratio = window.devicePixelRatio || 1;
  canvas.width = Math.max(1, Math.round(rect.width * ratio));
  canvas.height = Math.max(1, Math.round(rect.height * ratio));
  context.setTransform(ratio, 0, 0, ratio, 0, 0);
  draw();
}

function activePlot() {
  const mode = viewMode.value;
  if (mode === "heatmap") {
    const slice = data.heatmaps.find(item => item.index === Number(ellSlice.value));
    if (!slice) throw new Error("Slice ℓ non disponibile nei dati esportati.");
    return { mode, slice };
  }
  if (mode === "evolution") {
    const index = Number(kIndex.value);
    const curve = data.diagonal_evolution.find(item => item.k_index === index);
    if (!curve) throw new Error("Curva diagonale non disponibile nei dati esportati.");
    return { mode, index, curve };
  }
  return { mode };
}

function updateControls() {
  const mode = viewMode.value;
  document.getElementById("ellControl").classList.toggle("is-hidden", mode !== "heatmap");
  document.getElementById("kControl").classList.toggle("is-hidden", mode !== "evolution");
  document.getElementById("referenceControl").classList.toggle("is-hidden", mode !== "reference");
  chartPanel.classList.toggle("is-hidden", mode === "reference");
  referencePanel.classList.toggle("is-hidden", mode !== "reference");
  resetZoom.disabled = mode === "reference";

  if (mode === "heatmap") {
    const slice = activePlot().slice;
    chartTitle.textContent = `Heatmap Sℓ(k, k′) · ℓ = ${number(slice.ell, 5)}`;
    chartDescription.textContent = `Slice ${slice.index + 1} di ${data.metadata.ell_count}; intensità con scala logaritmica del modulo.`;
    chartStatus.textContent = `max |Sℓ| = ${scientific(slice.max_abs)} · k: ${number(data.k_grid[0])}–${number(data.k_grid.at(-1))} h/Mpc`;
  } else if (mode === "evolution") {
    const { index } = activePlot();
    kIndexLabel.textContent = ` · ${index + 1}/150`;
    chartTitle.textContent = "Evoluzione di Sℓ lungo la diagonale k = k′";
    chartDescription.textContent = `ℓ selezionabili sull’asse orizzontale · k = ${number(data.k_grid[index])} h/Mpc.`;
    chartStatus.textContent = `Indice griglia ${index + 1}/150 · i valori nulli sono omessi dalla scala logaritmica`;
  } else {
    referenceImage.src = `assets/${referenceSelect.value}`;
    referenceImage.alt = referenceSelect.options[referenceSelect.selectedIndex].text;
  }
  draw();
}

function resizeState() {
  const width = canvas.clientWidth;
  const height = canvas.clientHeight;
  const left = margin.left;
  const right = Math.max(left + 30, width - margin.right);
  const top = margin.top;
  const bottom = Math.max(top + 30, height - margin.bottom);
  return { width, height, left, right, top, bottom, plotWidth: right - left, plotHeight: bottom - top };
}

function drawAxes(state, xTicks, yTicks, xLabel, yLabel, xFormat, yFormat) {
  const { left, right, top, bottom, plotWidth, plotHeight } = state;
  context.save();
  context.strokeStyle = "#30413d";
  context.fillStyle = "#9aa8a6";
  context.lineWidth = 1;
  context.font = "10px DM Mono, monospace";
  context.textAlign = "center";
  context.textBaseline = "top";
  context.beginPath();
  context.moveTo(left, top);
  context.lineTo(left, bottom);
  context.lineTo(right, bottom);
  context.stroke();

  for (const tick of xTicks) {
    const x = left + tick.position * plotWidth;
    context.strokeStyle = "rgba(151, 174, 164, .13)";
    context.beginPath();
    context.moveTo(x, top);
    context.lineTo(x, bottom);
    context.stroke();
    context.fillStyle = "#9aa8a6";
    context.fillText(xFormat(tick.value), x, bottom + 10);
  }
  context.textAlign = "right";
  context.textBaseline = "middle";
  for (const tick of yTicks) {
    const y = bottom - tick.position * plotHeight;
    context.strokeStyle = "rgba(151, 174, 164, .13)";
    context.beginPath();
    context.moveTo(left, y);
    context.lineTo(right, y);
    context.stroke();
    context.fillStyle = "#9aa8a6";
    context.fillText(yFormat(tick.value), left - 9, y);
  }
  context.fillStyle = "#d0d9d4";
  context.textAlign = "center";
  context.textBaseline = "alphabetic";
  context.fillText(xLabel, left + plotWidth / 2, state.height - 8);
  context.save();
  context.translate(17, top + plotHeight / 2);
  context.rotate(-Math.PI / 2);
  context.fillText(yLabel, 0, 0);
  context.restore();
  context.restore();
}

function heatTicks(grid, bounds) {
  const { x0, x1, y0, y1 } = bounds;
  const positions = [0, .25, .5, .75, 1];
  return {
    x: positions.map(position => {
      const logValue = Math.log10(grid[0]) + (Math.log10(grid.at(-1)) - Math.log10(grid[0])) * (x0 + position * (x1 - x0));
      return { position, value: 10 ** logValue };
    }),
    y: positions.map(position => {
      const logValue = Math.log10(grid[0]) + (Math.log10(grid.at(-1)) - Math.log10(grid[0])) * (y0 + position * (y1 - y0));
      return { position, value: 10 ** logValue };
    })
  };
}

function colorFor(value, maximum) {
  if (value === 0 || maximum === 0) return [19, 32, 29];
  const intensity = Math.min(1, Math.sqrt(Math.abs(value) / maximum));
  const neutral = [16, 29, 27];
  const positive = [196, 240, 107];
  const negative = [80, 153, 202];
  const target = value > 0 ? positive : negative;
  return neutral.map((base, index) => Math.round(base + (target[index] - base) * intensity));
}

function drawHeatmap(state, slice) {
  const { left, right, top, bottom, plotWidth, plotHeight } = state;
  const count = data.k_grid.length;
  const stepX = plotWidth / count;
  const stepY = plotHeight / count;
  const fromX = Math.floor(zoom.x0 * count);
  const toX = Math.min(count, Math.ceil(zoom.x1 * count));
  const fromY = Math.floor(zoom.y0 * count);
  const toY = Math.min(count, Math.ceil(zoom.y1 * count));
  for (let row = fromY; row < toY; row += 1) {
    const y = bottom - (row + 1) * stepY;
    for (let column = fromX; column < toX; column += 1) {
      const value = slice.values[row][column];
      const [red, green, blue] = colorFor(value, slice.max_abs);
      context.fillStyle = `rgb(${red},${green},${blue})`;
      const x = left + column * stepX;
      context.fillRect(x, y, Math.ceil(stepX) + .25, Math.ceil(stepY) + .25);
    }
  }
  const ticks = heatTicks(data.k_grid, zoom);
  drawAxes(state, ticks.x, ticks.y, "k (h/Mpc)", "k′ (h/Mpc)", value => number(value, 3), value => number(value, 3));
}

function curveDomain(values) {
  const nonzero = values.filter(value => value > 0).map(Math.log10);
  if (!nonzero.length) return [-1, 1];
  const low = Math.floor(Math.min(...nonzero));
  const high = Math.ceil(Math.max(...nonzero));
  return low === high ? [low - 1, high + 1] : [low, high];
}

function drawEvolution(state, curve) {
  const { left, right, top, bottom, plotWidth, plotHeight } = state;
  const ell = data.ell;
  const xTicks = [0, .25, .5, .75, 1].map(position => ({
    position, value: ell[0] + position * (ell.at(-1) - ell[0])
  }));
  const [minLog, maxLog] = curveDomain(curve.values);
  const tickCount = Math.min(5, maxLog - minLog + 1);
  const yTicks = Array.from({ length: tickCount }, (_, index) => {
    const position = tickCount === 1 ? .5 : index / (tickCount - 1);
    return { position, value: minLog + position * (maxLog - minLog) };
  });
  drawAxes(state, xTicks, yTicks, "ℓ", "log₁₀(Sℓ)", value => number(value, 4), value => `10${superscript(Math.round(value))}`);
  const values = curve.values;
  context.save();
  context.beginPath();
  context.rect(left, top, plotWidth, plotHeight);
  context.clip();
  context.beginPath();
  context.strokeStyle = "#c4f06b";
  context.lineWidth = 2;
  context.lineJoin = "round";
  let started = false;
  values.forEach((value, index) => {
    if (value <= 0) { started = false; return; }
    const x = left + ((ell[index] - ell[0]) / (ell.at(-1) - ell[0])) * plotWidth;
    const y = bottom - ((Math.log10(value) - minLog) / (maxLog - minLog || 1)) * plotHeight;
    if (!started) { context.moveTo(x, y); started = true; }
    else context.lineTo(x, y);
  });
  context.stroke();
  context.restore();
}

function draw() {
  if (!data || viewMode.value === "reference") return;
  const state = resizeState();
  context.clearRect(0, 0, state.width, state.height);
  context.fillStyle = "#0b1513";
  context.fillRect(0, 0, state.width, state.height);
  plot = activePlot();
  if (plot.mode === "heatmap") drawHeatmap(state, plot.slice);
  else drawEvolution(state, plot.curve);
  if (pointer) showTooltip(pointer.x, pointer.y);
}

function superscript(value) {
  const digits = { "-": "⁻", "0": "⁰", "1": "¹", "2": "²", "3": "³", "4": "⁴", "5": "⁵", "6": "⁶", "7": "⁷", "8": "⁸", "9": "⁹" };
  return String(value).split("").map(character => digits[character]).join("");
}

function coordinates(event) {
  const rect = canvas.getBoundingClientRect();
  return { x: event.clientX - rect.left, y: event.clientY - rect.top };
}

function pixelToData(x, y) {
  const state = resizeState();
  const px = (x - state.left) / state.plotWidth;
  const py = 1 - (y - state.top) / state.plotHeight;
  if (px < 0 || px > 1 || py < 0 || py > 1) return null;
  if (plot.mode === "heatmap") {
    const column = Math.max(0, Math.min(data.k_grid.length - 1, Math.floor((zoom.x0 + px * (zoom.x1 - zoom.x0)) * data.k_grid.length)));
    const row = Math.max(0, Math.min(data.k_grid.length - 1, Math.floor((zoom.y0 + py * (zoom.y1 - zoom.y0)) * data.k_grid.length)));
    return { k: data.k_grid[column], kp: data.k_grid[row], value: plot.slice.values[row][column] };
  }
  const index = Math.max(0, Math.min(data.ell.length - 1, Math.round((zoom.x0 + px * (zoom.x1 - zoom.x0)) * (data.ell.length - 1))));
  return { ell: data.ell[index], value: plot.curve.values[index], index };
}

function showTooltip(x, y) {
  const point = pixelToData(x, y);
  if (!point) { tooltip.style.display = "none"; return; }
  const text = plot.mode === "heatmap"
    ? `k = ${scientific(point.k)} h/Mpc\nk′ = ${scientific(point.kp)} h/Mpc\nSℓ = ${scientific(point.value)}`
    : `ℓ = ${number(point.ell, 5)}\nk = k′ = ${scientific(data.k_grid[plot.index])} h/Mpc\nSℓ = ${scientific(point.value)}`;
  tooltip.textContent = text;
  tooltip.style.display = "block";
  const state = resizeState();
  tooltip.style.left = `${Math.max(4, Math.min(x + 13, state.width - 275))}px`;
  tooltip.style.top = `${Math.max(4, Math.min(y + 13, state.height - 85))}px`;
}

function zoomAt(x, y, factor) {
  const state = resizeState();
  const px = Math.max(0, Math.min(1, (x - state.left) / state.plotWidth));
  const py = Math.max(0, Math.min(1, 1 - (y - state.top) / state.plotHeight));
  const width = zoom.x1 - zoom.x0;
  const height = zoom.y1 - zoom.y0;
  const nextWidth = Math.max(.035, Math.min(1, width * factor));
  const nextHeight = Math.max(.035, Math.min(1, height * factor));
  const xAnchor = zoom.x0 + px * width;
  const yAnchor = zoom.y0 + py * height;
  zoom = {
    x0: Math.max(0, Math.min(1 - nextWidth, xAnchor - px * nextWidth)),
    x1: Math.max(nextWidth, Math.min(1, xAnchor + (1 - px) * nextWidth)),
    y0: Math.max(0, Math.min(1 - nextHeight, yAnchor - py * nextHeight)),
    y1: Math.max(nextHeight, Math.min(1, yAnchor + (1 - py) * nextHeight))
  };
  draw();
}

function panBy(dx, dy) {
  const state = resizeState();
  const shiftX = -dx / state.plotWidth * (zoom.x1 - zoom.x0);
  const shiftY = dy / state.plotHeight * (zoom.y1 - zoom.y0);
  const width = zoom.x1 - zoom.x0;
  const height = zoom.y1 - zoom.y0;
  const x0 = Math.max(0, Math.min(1 - width, zoom.x0 + shiftX));
  const y0 = Math.max(0, Math.min(1 - height, zoom.y0 + shiftY));
  zoom = { x0, x1: x0 + width, y0, y1: y0 + height };
}

async function loadData() {
  const response = await fetch("data/slices.json");
  if (!response.ok) throw new Error(`Caricamento dati non riuscito (${response.status}).`);
  data = await response.json();
  data.heatmaps.forEach(slice => {
    const option = document.createElement("option");
    option.value = String(slice.index);
    option.textContent = `ℓ = ${number(slice.ell, 5)} · slice ${slice.index + 1}`;
    ellSlice.append(option);
  });
  ellSlice.value = String(data.heatmaps[0].index);
  kIndex.max = String(data.k_grid.length - 1);
  kIndex.value = String(Math.min(89, data.k_grid.length - 1));
  updateControls();
  window.addEventListener("resize", resizeCanvas);
  resizeCanvas();
}

viewMode.addEventListener("change", () => { zoom = { x0: 0, x1: 1, y0: 0, y1: 1 }; updateControls(); });
ellSlice.addEventListener("change", updateControls);
kIndex.addEventListener("input", updateControls);
referenceSelect.addEventListener("change", updateControls);
resetZoom.addEventListener("click", () => { zoom = { x0: 0, x1: 1, y0: 0, y1: 1 }; draw(); });
canvas.addEventListener("pointermove", event => {
  const point = coordinates(event);
  if (dragStart) {
    const dx = point.x - dragStart.x;
    const dy = point.y - dragStart.y;
    panBy(dx, dy);
    dragStart = point;
    draw();
  } else {
    pointer = point;
    if (plot) showTooltip(point.x, point.y);
  }
});
canvas.addEventListener("pointerdown", event => {
  dragStart = coordinates(event);
  canvas.setPointerCapture(event.pointerId);
});
canvas.addEventListener("pointerup", () => { dragStart = null; });
canvas.addEventListener("pointercancel", () => { dragStart = null; });
canvas.addEventListener("pointerleave", () => { if (!dragStart) { pointer = null; tooltip.style.display = "none"; } });
canvas.addEventListener("wheel", event => {
  event.preventDefault();
  const point = coordinates(event);
  zoomAt(point.x, point.y, event.deltaY < 0 ? .8 : 1.25);
}, { passive: false });

loadData().catch(error => {
  chartTitle.textContent = "Impossibile caricare i dati della demo";
  chartDescription.textContent = error.message;
  chartStatus.textContent = "Avviare la demo tramite HTTP, non aprendo il file direttamente.";
  console.error(error);
});
