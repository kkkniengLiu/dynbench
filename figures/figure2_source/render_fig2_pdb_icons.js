import fs from "node:fs";
import path from "node:path";
import { fileURLToPath } from "node:url";
import { createRequire } from "node:module";

const require = createRequire(import.meta.url);
const { chromium } = require("playwright");

const here = path.dirname(fileURLToPath(import.meta.url));
const submissionRoot = path.resolve(here, "../../..");
const threeDmolPath = process.env.THREEDMOL_JS
  ? path.resolve(process.env.THREEDMOL_JS)
  : path.join(submissionRoot, ".tools", "3dmol", "3Dmol-min.js");
const frameDir = path.join(here, "frames");
const outputDir = path.join(here, "rendered");

const pdbSourceName = "9W18_chainA.pdb";
const pdbSource = fs.readFileSync(path.join(frameDir, pdbSourceName), "utf8");
const viewpoints = [
  { x: 8, y: -18, z: -2 },
  { x: 14, y: -10, z: 3 },
  { x: 5, y: 0, z: -4 },
  { x: -4, y: 10, z: 2 },
  { x: -10, y: 18, z: 5 },
];

fs.mkdirSync(outputDir, { recursive: true });
if (!fs.existsSync(threeDmolPath)) {
  throw new Error("Set THREEDMOL_JS to a local 3Dmol-min.js file.");
}

const layouts = [
  {
    file: "image.png",
    width: 375,
    height: 70,
    color: "#2E5FA3",
    order: [0, 2, 4, 1, 3, 0],
    boxes: [
      [5, 2, 53, 48], [66, 18, 52, 48], [127, 0, 54, 50],
      [190, 15, 52, 48], [250, 2, 53, 49], [311, 17, 51, 47],
    ],
  },
  {
    file: "image2.png",
    width: 382,
    height: 50,
    color: "#7655A4",
    order: [0, 1, 2, 3, 4],
    boxes: [[1, 1, 58, 47], [76, 1, 58, 47], [151, 1, 58, 47], [249, 1, 58, 47], [324, 1, 57, 47]],
    ellipsis: [224, 20],
  },
  {
    file: "image3.png",
    width: 365,
    height: 36,
    color: "#C65B52",
    order: [0, 3, 1, 4],
    boxes: [[1, 0, 52, 35], [78, 0, 52, 35], [155, 0, 52, 35], [312, 0, 52, 35]],
    ellipsis: [254, 12],
  },
  {
    file: "image4.png",
    width: 365,
    height: 36,
    color: "#7655A4",
    order: [0, 1, 2, 4],
    boxes: [[1, 0, 52, 35], [78, 0, 52, 35], [155, 0, 52, 35], [312, 0, 52, 35]],
    ellipsis: [254, 12],
  },
  {
    file: "image5.png",
    width: 345,
    height: 36,
    color: "#68727C",
    order: [0, 1, 2, 4],
    boxes: [[1, 0, 50, 35], [72, 0, 50, 35], [143, 0, 50, 35], [294, 0, 50, 35]],
    ellipsis: [239, 12],
  },
];

const browser = await chromium.launch({
  headless: true,
  executablePath: "C:/Program Files/Google/Chrome/Application/chrome.exe",
});
const page = await browser.newPage({ viewport: { width: 800, height: 800 }, deviceScaleFactor: 3 });
await page.setContent("<html><body style='margin:0;background:transparent'><div id='viewer' style='width:420px;height:420px'></div></body></html>");
await page.addScriptTag({ path: threeDmolPath });

const rendered = await page.evaluate(async ({ pdb, viewpoints }) => {
  const host = document.getElementById("viewer");
  const viewer = $3Dmol.createViewer(host, { backgroundColor: "white", backgroundAlpha: 0 });
  const images = [];
  for (const view of viewpoints) {
    viewer.removeAllModels();
    viewer.addModel(pdb, "pdb");
    viewer.setStyle({}, { cartoon: { color: "#586A78", opacity: 1.0 } });
    viewer.zoomTo();
    viewer.rotate(view.x, "x");
    viewer.rotate(view.y, "y");
    viewer.rotate(view.z, "z");
    viewer.zoom(1.25);
    viewer.render();
    await new Promise((resolve) => setTimeout(resolve, 80));
    images.push(viewer.pngURI());
  }
  return images;
}, { pdb: pdbSource, viewpoints });

for (const layout of layouts) {
  await page.setViewportSize({ width: layout.width, height: layout.height });
  await page.setContent(`<html><body style="margin:0;overflow:hidden;background:transparent"><canvas id="c" width="${layout.width * 3}" height="${layout.height * 3}" style="width:${layout.width}px;height:${layout.height}px"></canvas></body></html>`);
  await page.evaluate(async ({ layout, rendered }) => {
    const scale = 3;
    const canvas = document.getElementById("c");
    const context = canvas.getContext("2d");
    context.scale(scale, scale);
    context.globalCompositeOperation = "source-over";
    const load = (src) => new Promise((resolve, reject) => {
      const image = new Image();
      image.onload = () => resolve(image);
      image.onerror = reject;
      image.src = src;
    });
    const images = await Promise.all(rendered.map(load));
    for (let i = 0; i < layout.order.length; i += 1) {
      const [x, y, width, height] = layout.boxes[i];
      const source = images[layout.order[i]];
      const icon = document.createElement("canvas");
      icon.width = source.naturalWidth;
      icon.height = source.naturalHeight;
      const iconContext = icon.getContext("2d");
      iconContext.drawImage(source, 0, 0);
      iconContext.globalCompositeOperation = "source-in";
      iconContext.fillStyle = layout.color;
      iconContext.fillRect(0, 0, icon.width, icon.height);
      context.drawImage(icon, x, y, width, height);
    }
    if (layout.ellipsis) {
      context.fillStyle = "#68727C";
      context.font = "18px Arial";
      context.textAlign = "center";
      context.textBaseline = "middle";
      context.fillText("...", layout.ellipsis[0], layout.ellipsis[1]);
    }
  }, { layout, rendered });
  const canvas = page.locator("#c");
  await canvas.screenshot({ path: path.join(outputDir, layout.file), omitBackground: true });
}

await browser.close();
console.log(`Rendered ${layouts.length} deterministic PDB icon strips from ${pdbSourceName}.`);
