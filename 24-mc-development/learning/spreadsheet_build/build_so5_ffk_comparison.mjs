import fs from "node:fs/promises";
import path from "node:path";
import { SpreadsheetFile, Workbook } from "@oai/artifact-tool";

const workspace = "C:/Users/researcher/Documents/ChatGPT/fuzzy sphere技术学习";
const atlasDir = path.join(workspace, "dqcp_reproduction/dqcp_analysis/results/so5_ffk_atlas");
const outputDir = path.join(workspace, "outputs/research-notes");
const outputPath = path.join(outputDir, "SO5_DQCP_FFK_优化前后对比.xlsx");

function parseCSV(text) {
  const rows = [];
  let row = [];
  let field = "";
  let quoted = false;
  for (let i = 0; i < text.length; i++) {
    const char = text[i];
    if (quoted) {
      if (char === '"' && text[i + 1] === '"') {
        field += '"';
        i++;
      } else if (char === '"') {
        quoted = false;
      } else {
        field += char;
      }
    } else if (char === '"') {
      quoted = true;
    } else if (char === ",") {
      row.push(field);
      field = "";
    } else if (char === "\n") {
      row.push(field.replace(/\r$/, ""));
      rows.push(row);
      row = [];
      field = "";
    } else {
      field += char;
    }
  }
  if (field.length || row.length) {
    row.push(field.replace(/\r$/, ""));
    rows.push(row);
  }
  const headers = rows.shift() ?? [];
  return rows
    .filter((values) => values.some((value) => value !== ""))
    .map((values) => Object.fromEntries(headers.map((header, index) => [header, values[index] ?? ""])));
}

async function readCSV(name) {
  return parseCSV(await fs.readFile(path.join(atlasDir, name), "utf8"));
}

function num(value) {
  if (value === null || value === undefined || String(value).trim() === "") return null;
  const parsed = Number(value);
  return Number.isFinite(parsed) ? parsed : null;
}

function int(value) {
  const parsed = num(value);
  return parsed === null ? null : Math.trunc(parsed);
}

function category(name) {
  const values = {
    I: "恒等/真空锚点",
    phi: "SO(5)序参量",
    T: "相关张量标量",
    J: "守恒SO(5)流",
    M_6pi: "相关6π monopole",
    S: "最低非平凡singlet",
    stress: "应力张量",
    X_35: "高阶primary候选",
    X_10: "高阶primary候选",
    X_14: "高阶primary候选/稠密通道",
    M_8pi: "无关8π monopole",
    S_minus: "宇称奇singlet",
  };
  return values[name] ?? "其他共形族";
}

function originalLabel(row) {
  return "raw_level_unclassified";
}

function optimizedLabel(row) {
  const cls = row.paper_classification || "U";
  if (cls === "I") return "identity/protected anchor";
  if (cls === "P") return "primary candidate";
  if (cls === "D") return "descendant candidate";
  return "unclassified; K² review";
}

const spectrum = await readCSV("spectrum_levels.csv");
const families = await readCSV("conformal_families.csv");
const opes = await readCSV("ope_coefficients.csv");
const queue = await readCSV("dqcp_k_retest_queue.csv");
const matrixEdges = await readCSV("raw_matrix_elements.csv");
const summaries = await readCSV("classification_summary.csv");

const computedSpectrum = spectrum.filter((row) => [6, 7, 8].includes(int(row.norb)));
const namedFamilies = families.filter((row) => row.operator_name && row.operator_name !== "I");
const identityFamily = families.find((row) => row.operator_name === "I");
if (identityFamily) namedFamilies.unshift(identityFamily);

const workbook = Workbook.create();
const summarySheet = workbook.worksheets.add("摘要");
const namedSheet = workbook.worksheets.add("主算符摘要");
const spectrumSheet = workbook.worksheets.add("全谱对比");
const queueSheet = workbook.worksheets.add("重点后裔");
const opeSheet = workbook.worksheets.add("OPE对比");
const edgeSheet = workbook.worksheets.add("原始矩阵元");
const notesSheet = workbook.worksheets.add("说明与来源");

const colors = {
  navy: "#17324D",
  blue: "#245B78",
  teal: "#0F766E",
  lightBlue: "#E8F1F5",
  lightTeal: "#E7F5F2",
  gray: "#F3F5F7",
  line: "#CED7DE",
  red: "#FDE8E7",
  redText: "#A61B1B",
  amber: "#FFF4D6",
  amberText: "#8A5A00",
  green: "#E5F4EA",
  greenText: "#166534",
  white: "#FFFFFF",
};

function title(sheet, range, text) {
  sheet.getRange(range).merge();
  const cell = sheet.getRange(range.split(":")[0]);
  cell.values = [[text]];
  cell.format = {
    fill: colors.navy,
    font: { bold: true, color: colors.white },
    verticalAlignment: "center",
    horizontalAlignment: "left",
  };
  sheet.getRange(range).format.rowHeight = 30;
}

function sectionHeader(range) {
  range.format = {
    fill: colors.blue,
    font: { bold: true, color: colors.white },
    verticalAlignment: "center",
    wrapText: true,
    borders: { preset: "outside", style: "thin", color: colors.line },
  };
  range.format.rowHeight = 30;
}

function addTable(sheet, range, name) {
  const table = sheet.tables.add(range, true, name);
  table.style = "TableStyleMedium2";
  table.showFilterButton = true;
  return table;
}

function setWidths(sheet, widths) {
  for (const [column, width] of Object.entries(widths)) {
    sheet.getRange(`${column}:${column}`).format.columnWidth = width;
  }
}

function addPriorityFormatting(range, colLetter, firstRow, lastRow) {
  const target = range;
  target.conditionalFormats.addCustom(`=$${colLetter}${firstRow}="high"`, {
    fill: colors.red,
    font: { color: colors.redText, bold: true },
  });
  target.conditionalFormats.addCustom(`=$${colLetter}${firstRow}="medium"`, {
    fill: colors.amber,
    font: { color: colors.amberText },
  });
  target.conditionalFormats.addCustom(`=$${colLetter}${firstRow}="anchor"`, {
    fill: colors.green,
    font: { color: colors.greenText, bold: true },
  });
}

// Summary sheet
summarySheet.showGridLines = false;
title(summarySheet, "A1:H1", "SO(5) DQCP：Fitzpatrick 物理优化前后对比");
summarySheet.getRange("A3:H3").merge();
summarySheet.getRange("A3").values = [[
  "结论：本阶段优化了算符分类、共形族归属、置信度和 K² 复核顺序；没有改变 Hamiltonian、能谱数值或已有四类 OPE 数值。",
]];
summarySheet.getRange("A3:H3").format = {
  fill: colors.lightTeal,
  font: { bold: true, color: "#134E4A" },
  wrapText: true,
  verticalAlignment: "center",
  borders: { preset: "outside", style: "thin", color: "#8CC8BE" },
};
summarySheet.getRange("A3:H3").format.rowHeight = 42;
summarySheet.getRange("A5:B5").values = [["指标", "结果"]];
sectionHeader(summarySheet.getRange("A5:B5"));
summarySheet.getRange("A6:A13").values = [
  ["N=6–8 原始能级数"],
  ["优化后 primary 候选"],
  ["优化后 descendant 候选"],
  ["仍未分类 U"],
  ["保护/标定锚点"],
  ["K² 重点复核队列"],
  ["规范化 OPE 记录"],
  ["非 OPE 原始矩阵元边"],
];
summarySheet.getRange("B6:B13").formulas = [
  [`=COUNTA('全谱对比'!$A$4:$A$${computedSpectrum.length + 3})`],
  [`=COUNTIF('全谱对比'!$N$4:$N$${computedSpectrum.length + 3},"P")`],
  [`=COUNTIF('全谱对比'!$N$4:$N$${computedSpectrum.length + 3},"D")`],
  [`=COUNTIF('全谱对比'!$N$4:$N$${computedSpectrum.length + 3},"U")`],
  [`=COUNTIF('全谱对比'!$S$4:$S$${computedSpectrum.length + 3},"anchor")`],
  [`=COUNTA('重点后裔'!$A$4:$A$${queue.length + 3})`],
  [`=COUNTA('OPE对比'!$A$4:$A$${opes.length + 3})`],
  [`=COUNTA('原始矩阵元'!$A$4:$A$${matrixEdges.length + 3})`],
];
summarySheet.getRange("A6:B13").format.borders = { preset: "all", style: "thin", color: colors.line };
summarySheet.getRange("B6:B13").format = {
  fill: colors.lightBlue,
  font: { bold: true, color: colors.navy },
  numberFormat: "#,##0",
  horizontalAlignment: "right",
};
summarySheet.getRange("D5:H5").values = [["尺寸", "总能级", "P", "D", "U"]];
sectionHeader(summarySheet.getRange("D5:H5"));
summarySheet.getRange(`D6:H${summaries.length + 5}`).values = summaries.map((row) => [
  int(row.norb), int(row.total_levels), int(row.primary), int(row.descendant), int(row.unclassified),
]);
summarySheet.getRange(`D6:H${summaries.length + 5}`).format.numberFormat = "#,##0";
summarySheet.getRange("A16:H16").merge();
summarySheet.getRange("A16").values = [["比较口径"]];
summarySheet.getRange("A16:H16").format = { fill: colors.blue, font: { bold: true, color: colors.white } };
summarySheet.getRange("A17:H21").values = [
  ["原来", "N=6–8 本地谱只保存精确量子数，master 表统一标为 raw_level_unclassified。", null, null, null, null, null, null],
  ["优化后 L0", "保留精确 SO(5) 表示、自旋和时空宇称。", null, null, null, null, null, null],
  ["优化后 L1", "按 Table VI 通道序号转移 P/D/U，并计算同尺寸整数塔残差。", null, null, null, null, null, null],
  ["尚未完成 L2", "四味 DQCP 专用 K†K 尚未计算；六味 O(5) 向量模型系数不可直接复用。", null, null, null, null, null, null],
  ["OPE", "四个低交换态的数值不变；新增通道、保护性、归一化和 K 状态标签。", null, null, null, null, null, null],
];
for (let row = 17; row <= 21; row++) summarySheet.getRange(`B${row}:H${row}`).merge();
summarySheet.getRange("A17:H21").format = { wrapText: true, verticalAlignment: "top" };
summarySheet.getRange("A17:A21").format = { fill: colors.gray, font: { bold: true, color: colors.navy } };
summarySheet.getRange("A17:H21").format.rowHeight = 32;
setWidths(summarySheet, { A: 24, B: 16, C: 3, D: 12, E: 14, F: 10, G: 10, H: 10 });
summarySheet.freezePanes.freezeRows(3);

// Named primary summary
namedSheet.showGridLines = false;
title(namedSheet, "A1:N1", "十二条命名主算符：原始数值与优化后物理标签");
const namedHeaders = [
  "算符", "物理类别", "SO(5)", "ℓ", "宇称", "Δ(N=6)", "Δ(N=7)", "Δ(N=8)",
  "Δ(N=10参考)", "N8−N6", "原始分类", "优化后分类", "数值变化", "K²状态/优先级",
];
namedSheet.getRange("A3:N3").values = [namedHeaders];
sectionHeader(namedSheet.getRange("A3:N3"));
const namedRows = namedFamilies.map((row) => [
  row.operator_name,
  category(row.operator_name),
  row.so5_rep,
  int(row.spin),
  row.parity,
  num(row.delta_n6),
  num(row.delta_n7),
  num(row.delta_n8),
  num(row.delta_n10),
  null,
  "raw_level_unclassified",
  row.operator_name === "I" ? "I / protected anchor" : "P / primary family",
  null,
  `${row.protected === "True" || row.protected === "true" ? "anchor" : row.family_k_priority}; DQCP K² pending`,
]);
namedSheet.getRange(`A4:N${namedRows.length + 3}`).values = namedRows;
for (let r = 4; r <= namedRows.length + 3; r++) {
  namedSheet.getRange(`J${r}`).formulas = [[`=H${r}-F${r}`]];
  namedSheet.getRange(`M${r}`).formulas = [[`=MAX(ABS(F${r}-F${r}),ABS(G${r}-G${r}),ABS(H${r}-H${r}))`]];
}
namedSheet.getRange(`F4:J${namedRows.length + 3}`).format.numberFormat = "0.000000";
namedSheet.getRange(`M4:M${namedRows.length + 3}`).format.numberFormat = "0.000000";
namedSheet.getRange(`K4:N${namedRows.length + 3}`).format.wrapText = true;
addTable(namedSheet, `A3:N${namedRows.length + 3}`, "NamedOperatorsTable");
setWidths(namedSheet, { A: 15, B: 23, C: 12, D: 8, E: 9, F: 14, G: 14, H: 14, I: 16, J: 14, K: 24, L: 24, M: 14, N: 28 });
namedSheet.freezePanes.freezeRows(3);

// Full spectrum comparison
spectrumSheet.showGridLines = false;
title(spectrumSheet, "A1:T1", "N=6–8 全谱：原始记录与 FFK-informed 分类对比");
const spectrumHeaders = [
  "N", "record_id", "source_file", "source_row", "SO(5)", "ℓ", "宇称", "通道序号", "算符",
  "原始Δ", "优化后Δ", "Δ变化", "原始分类", "P/D/U", "共形族", "后裔level", "塔残差",
  "分类置信度", "K²优先级", "复核原因",
];
spectrumSheet.getRange("A3:T3").values = [spectrumHeaders];
sectionHeader(spectrumSheet.getRange("A3:T3"));
const spectrumRows = computedSpectrum.map((row) => [
  int(row.norb), row.record_id, row.source_file, int(row.source_row), row.so5_rep, int(row.spin), row.parity,
  int(row.channel_ordinal), row.operator_name, num(row.delta), num(row.delta), null, originalLabel(row),
  row.paper_classification || "U", row.family_id, int(row.descendant_level), num(row.conformal_residual),
  row.classification_confidence, row.k_retest_priority, row.k_retest_reason,
]);
spectrumSheet.getRange(`A4:T${spectrumRows.length + 3}`).values = spectrumRows;
spectrumSheet.getRange("L4").formulas = [["=K4-J4"]];
spectrumSheet.getRange(`L4:L${spectrumRows.length + 3}`).fillDown();
spectrumSheet.getRange(`J4:L${spectrumRows.length + 3}`).format.numberFormat = "0.000000";
spectrumSheet.getRange(`Q4:Q${spectrumRows.length + 3}`).format.numberFormat = "+0.000;-0.000;0.000";
spectrumSheet.getRange(`R4:T${spectrumRows.length + 3}`).format.wrapText = true;
addTable(spectrumSheet, `A3:T${spectrumRows.length + 3}`, "FullSpectrumComparisonTable");
addPriorityFormatting(spectrumSheet.getRange(`S4:S${spectrumRows.length + 3}`), "S", 4, spectrumRows.length + 3);
spectrumSheet.getRange(`Q4:Q${spectrumRows.length + 3}`).conditionalFormats.add("cellIs", {
  operator: "greaterThanOrEqual", formula: 0.2, format: { fill: colors.red, font: { color: colors.redText } },
});
spectrumSheet.getRange(`Q4:Q${spectrumRows.length + 3}`).conditionalFormats.add("cellIs", {
  operator: "lessThanOrEqual", formula: -0.2, format: { fill: colors.red, font: { color: colors.redText } },
});
setWidths(spectrumSheet, { A: 8, B: 18, C: 28, D: 12, E: 12, F: 8, G: 8, H: 12, I: 14, J: 14, K: 14, L: 12, M: 24, N: 10, O: 28, P: 12, Q: 13, R: 20, S: 13, T: 38 });
spectrumSheet.freezePanes.freezeRows(3);
spectrumSheet.freezePanes.freezeColumns(2);

// K retest queue
queueSheet.showGridLines = false;
title(queueSheet, "A1:O1", "重点后裔与未分类态：DQCP K†K 复核队列");
const queueHeaders = [
  "N", "record_id", "Δ", "SO(5)", "ℓ", "宇称", "原始分类", "优化后P/D/U", "算符", "共形族",
  "塔残差", "同通道最近间隔", "跨N最大步长", "K²优先级", "原因",
];
queueSheet.getRange("A3:O3").values = [queueHeaders];
sectionHeader(queueSheet.getRange("A3:O3"));
const queueRows = queue.map((row) => [
  int(row.norb), row.record_id, num(row.delta), row.so5_rep, int(row.spin), row.parity,
  "raw_level_unclassified", row.paper_classification || "U", row.operator_name, row.family_id,
  num(row.conformal_residual), num(row.nearest_same_sector_gap), num(row.cross_n_max_step),
  row.k_retest_priority, row.k_retest_reason,
]);
queueSheet.getRange(`A4:O${queueRows.length + 3}`).values = queueRows;
queueSheet.getRange(`C4:C${queueRows.length + 3}`).format.numberFormat = "0.000000";
queueSheet.getRange(`K4:M${queueRows.length + 3}`).format.numberFormat = "+0.000;-0.000;0.000";
queueSheet.getRange(`N4:O${queueRows.length + 3}`).format.wrapText = true;
addTable(queueSheet, `A3:O${queueRows.length + 3}`, "KRetestQueueTable");
addPriorityFormatting(queueSheet.getRange(`N4:N${queueRows.length + 3}`), "N", 4, queueRows.length + 3);
setWidths(queueSheet, { A: 8, B: 18, C: 14, D: 12, E: 8, F: 8, G: 24, H: 16, I: 14, J: 28, K: 13, L: 17, M: 16, N: 13, O: 42 });
queueSheet.freezePanes.freezeRows(3);
queueSheet.freezePanes.freezeColumns(2);

// OPE comparison
opeSheet.showGridLines = false;
title(opeSheet, "A1:R1", "SO(5) DQCP OPE：数值保持与物理标签增强");
const opeHeaders = [
  "记录类型", "quantity", "通道", "交换算符", "SO(5)", "ℓ", "宇称", "N/拟合范围",
  "原始值", "优化后值", "数值变化", "论文比较值", "归一化", "保护性", "原始状态",
  "优化后K²状态", "Fitzpatrick解释", "来源",
];
opeSheet.getRange("A3:R3").values = [opeHeaders];
sectionHeader(opeSheet.getRange("A3:R3"));
const opeRows = opes.map((row) => [
  row.record_type, row.quantity, row.channel, row.exchange_operator, row.exchange_rep,
  int(row.exchange_spin), row.exchange_parity, row.norb || row.fit_sizes, num(row.value), num(row.value), null,
  num(row.convention_matched_paper_value || row.paper_value), row.normalization, row.protection,
  "unprojected finite-size matrix element", row.dqcp_k_status, row.fitzpatrick_interpretation, row.source_file,
]);
opeSheet.getRange(`A4:R${opeRows.length + 3}`).values = opeRows;
opeSheet.getRange("K4").formulas = [["=J4-I4"]];
opeSheet.getRange(`K4:K${opeRows.length + 3}`).fillDown();
opeSheet.getRange(`I4:L${opeRows.length + 3}`).format.numberFormat = "0.000000";
opeSheet.getRange(`M4:R${opeRows.length + 3}`).format.wrapText = true;
addTable(opeSheet, `A3:R${opeRows.length + 3}`, "OPEComparisonTable");
setWidths(opeSheet, { A: 23, B: 30, C: 32, D: 16, E: 12, F: 8, G: 8, H: 16, I: 14, J: 14, K: 12, L: 15, M: 22, N: 20, O: 30, P: 38, Q: 48, R: 30 });
opeSheet.freezePanes.freezeRows(3);
opeSheet.freezePanes.freezeColumns(2);

// Raw matrix elements, deliberately separate from OPEs
edgeSheet.showGridLines = false;
title(edgeSheet, "A1:O1", "原始矩阵元：未施加 CFT prefactor，不作为 OPE 系数");
const edgeHeaders = [
  "edge_id", "N", "source", "target", "微观算符", "L", "M", "forward |M|", "backward |M|",
  "伴随误差", "source SO(5),ℓ", "target SO(5),ℓ", "归一化", "状态", "物理说明",
];
edgeSheet.getRange("A3:O3").values = [edgeHeaders];
sectionHeader(edgeSheet.getRange("A3:O3"));
const edgeRows = matrixEdges.map((row) => [
  row.edge_id, int(row.norb), row.source_operator_id, row.target_operator_id, row.microscopic_operator,
  int(row.L), int(row.M), num(row.forward_abs_value), num(row.backward_abs_value), num(row.hermitian_error_abs),
  `${row.source_so5_rep}, l=${row.source_spin}`, `${row.target_so5_rep}, l=${row.target_spin}`,
  row.normalization, row.value_status, row.note,
]);
edgeSheet.getRange(`A4:O${edgeRows.length + 3}`).values = edgeRows;
edgeSheet.getRange(`H4:J${edgeRows.length + 3}`).format.numberFormat = "0.000000E+00";
edgeSheet.getRange(`M4:O${edgeRows.length + 3}`).format.wrapText = true;
addTable(edgeSheet, `A3:O${edgeRows.length + 3}`, "RawMatrixElementsTable");
setWidths(edgeSheet, { A: 25, B: 8, C: 23, D: 23, E: 20, F: 8, G: 8, H: 16, I: 16, J: 15, K: 18, L: 18, M: 25, N: 38, O: 50 });
edgeSheet.freezePanes.freezeRows(3);
edgeSheet.freezePanes.freezeColumns(2);

// Notes and sources
notesSheet.showGridLines = false;
title(notesSheet, "A1:F1", "说明、判据与来源");
notesSheet.getRange("A3:F3").values = [["项目", "内容", "口径", "状态", "来源文件/链接", "备注"]];
sectionHeader(notesSheet.getRange("A3:F3"));
const notesRows = [
  ["模型边界", "四味半填充 SO(5) DQCP", "不可复用六味 O(5) 向量模型的拟合生成元系数", "已执行", "dqcp_reproduction/dqcp_analysis/so5_dqcp_ope.jl", "只迁移 FFK 分类原则"],
  ["原始谱", "N=6,7,8 共 512 条", "精确 SO(5)、spin、parity；原 master 分类 U", "已保留", "so5_nm6/7/8_spectrum*.csv", "能量和Δ不修改"],
  ["优化谱 L1", "Table VI P/D/U 通道序号转移", "后裔用同尺寸父态计算 ΔD−ΔP−n", "已完成", "spectrum_levels.csv", "仍可能受能级交叉影响"],
  ["优化谱 L2", "DQCP 专用 K†K", "小 K² 核区分 primary/descendant", "尚未计算", "dqcp_k_retest_queue.csv", "173 条论文窗口任务"],
  ["OPE", "φφ→S,J,T,stress", "paper_unit_2pt；stress 另有 √2 约定转换", "已组织", "ope_coefficients.csv", "数值未被 K 投影改变"],
  ["原始矩阵元", "N=4 atlas 64 边", "没有 CFT prefactor / primary inference", "单独保存", "raw_matrix_elements.csv", "不可作为 bootstrap OPE"],
  ["FFK 生成元", "primary/descendant 识别", "IR conformal generators", "方法来源", "https://arxiv.org/abs/2409.02998", "Fardelli–Fitzpatrick–Katz"],
  ["FFK OPE", "K² 小本征值子空间保护 primary", "高阶 OPE 混合控制", "方法来源", "https://arxiv.org/abs/2602.04958", "DQCP 尚需专用实现"],
  ["重组报告", "完整中文解释", "641 谱记录、24 共形族、29 OPE 记录", "已完成", "dqcp_reproduction/docs/so5_ffk_reclassification_20260901.md", "本工作簿的文字依据"],
];
notesSheet.getRange(`A4:F${notesRows.length + 3}`).values = notesRows;
notesSheet.getRange(`A4:F${notesRows.length + 3}`).format = { wrapText: true, verticalAlignment: "top" };
notesSheet.getRange(`A4:F${notesRows.length + 3}`).format.rowHeight = 42;
addTable(notesSheet, `A3:F${notesRows.length + 3}`, "MethodsAndSourcesTable");
setWidths(notesSheet, { A: 20, B: 32, C: 42, D: 16, E: 58, F: 36 });
notesSheet.freezePanes.freezeRows(3);

await fs.mkdir(outputDir, { recursive: true });

// Compact verification before export.
const summaryInspect = await workbook.inspect({
  kind: "table",
  range: "摘要!A1:H21",
  include: "values,formulas",
  tableMaxRows: 24,
  tableMaxCols: 10,
  maxChars: 12000,
});
console.log(summaryInspect.ndjson);
const formulaErrors = await workbook.inspect({
  kind: "match",
  searchTerm: "#REF!|#DIV/0!|#VALUE!|#NAME\\?|#N/A",
  options: { useRegex: true, maxResults: 300 },
  summary: "final formula error scan",
});
console.log(formulaErrors.ndjson);

const previews = [
  ["摘要", "A1:H21"],
  ["主算符摘要", `A1:N${namedRows.length + 3}`],
  ["全谱对比", "A1:T18"],
  ["重点后裔", "A1:O18"],
  ["OPE对比", "A1:R18"],
  ["原始矩阵元", "A1:O16"],
  ["说明与来源", `A1:F${notesRows.length + 3}`],
];
for (const [sheetName, range] of previews) {
  const preview = await workbook.render({ sheetName, range, scale: 1.2, format: "png" });
  await fs.writeFile(
    path.join(outputDir, `preview_${sheetName}.png`),
    new Uint8Array(await preview.arrayBuffer()),
  );
}

const output = await SpreadsheetFile.exportXlsx(workbook);
await output.save(outputPath);
console.log(`WROTE ${outputPath}`);
