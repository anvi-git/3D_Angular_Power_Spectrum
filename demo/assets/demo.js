"use strict";

const figureSelect = document.getElementById("figureSelect");
const figureLink = document.getElementById("figureLink");
const figureImage = document.getElementById("figureImage");
const figureStatus = document.getElementById("figureStatus");
const figureCaption = document.getElementById("figureCaption");
const figureDescription = document.getElementById("figureDescription");
let figures = new Map();

function showSelectedFigure() {
  const option = figureSelect.selectedOptions[0];
  const figure = figures.get(option.value);
  const path = `assets/${option.value}`;
  figureStatus.textContent = "";
  figureImage.hidden = false;
  figureImage.alt = figure?.alt || option.textContent;
  figureCaption.textContent = figure?.caption || option.dataset.caption || option.textContent;
  figureDescription.textContent = figure?.description || option.dataset.description || "";
  figureLink.href = path;
  figureLink.setAttribute("aria-label", `Open ${option.textContent} at full size`);
  figureImage.onload = () => {
    figureImage.hidden = false;
    figureStatus.textContent = "";
  };
  figureImage.onerror = () => {
    figureImage.hidden = true;
    figureStatus.textContent = `Could not load ${option.textContent}. Check that the asset is present in demo/assets/.`;
  };
  figureImage.src = path;
  if (figureImage.complete) {
    if (figureImage.naturalWidth > 0) figureImage.onload();
    else figureImage.onerror();
  }
}

async function loadFigureDescriptions() {
  const response = await fetch("data/figures.json");
  if (!response.ok) throw new Error(`Could not load figure descriptions (${response.status}).`);
  const descriptions = await response.json();
  figures = new Map(descriptions.map(figure => [figure.file, figure]));
  showSelectedFigure();
}

figureSelect.addEventListener("change", showSelectedFigure);
showSelectedFigure();
loadFigureDescriptions().catch(error => {
  figureStatus.textContent = "Figure descriptions could not be loaded. The selected image can still be viewed.";
  console.error(error);
});
