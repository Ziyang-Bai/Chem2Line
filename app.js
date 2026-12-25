import { setupTools } from './tools.js';
import { lookup, standardName } from './pubchem.js';

const input = document.getElementById('smiles_input');
const loadButton = document.getElementById('load');
const status = document.getElementById('standard_name');
const drawing = document.getElementById('drawing');
const sizeInput = document.getElementById('canvasSizeInput');
const online = document.getElementById('pubchemOnline');
const forceSMILES = document.getElementById('forceSMILES');
const logPanel = document.getElementById('log-panel');
let debugMode = localStorage.getItem('chem2line_debug_mode') === '1';
const auto3D = document.getElementById('auto-3d');
const tools = setupTools(document.getElementById('tools'), { highlight, load: loadMolecule });
let viewer;
let currentCanonical;
let currentSource;
let activeSmarts = '';
let revision = 0;
let canvasSize;
let lastSVG;
let pending;

function setHealthStatus(target, state, text) {
    const light = document.getElementById(target + '-light');
    const label = document.getElementById(target + '-health-text');
    if (light) {
        light.classList.remove('light-red', 'light-yellow', 'light-green');
        if (state === 'green') light.classList.add('light-green');
        else if (state === 'yellow') light.classList.add('light-yellow');
        else light.classList.add('light-red');
    }
    if (label && text) label.innerText = text;
}

async function updateModel() {
    const smiles = currentCanonical;
    document.getElementById('right-panel').classList.toggle('show-model', auto3D.checked && !!smiles);
    if (!auto3D.checked || !smiles) {
        viewer?.showModel(null);
        return;
    }
    try {
        viewer = await import('./viewer3d.js');
        if (auto3D.checked && currentCanonical === smiles) {
            viewer.resizeViewer(canvasSize);
            viewer.showModel(smiles);
        }
    } catch (error) {
        document.getElementById('model-status').textContent = '3D 模块加载失败：' + error.message;
    }
}

auto3D.onchange = updateModel;

function debugLog(message) {
    if (debugMode) console.debug('[Chem2Line]', message);
    if (!logPanel.hidden) {
        logPanel.append(message + '\n');
        logPanel.scrollTop = logPanel.scrollHeight;
    }
}

function cancelQuery() {
    if (pending) {
        pending.abort();
        pending = null;
        status.textContent = '';
    }
}

online.checked = localStorage.getItem('chem2line_pubchem_online') !== '0';
forceSMILES.checked = localStorage.getItem('chem2line_force_smiles') === '1';
online.onchange = () => {
    if (!online.checked) cancelQuery();
    localStorage.setItem('chem2line_pubchem_online', online.checked ? '1' : '0');
};
forceSMILES.onchange = () => {
    if (forceSMILES.checked) cancelQuery();
    localStorage.setItem('chem2line_force_smiles', forceSMILES.checked ? '1' : '0');
};

window.c2l = window.chem2line = async function(command) {
    const [key, value] = String(command).trim().toLowerCase().split(/\s+/);
    if (value === 'on' || value === 'off') {
        const enabled = value === 'on';
        if (key === 'pubchem' || key === 'force-smiles') {
            const checkbox = key === 'pubchem' ? online : forceSMILES;
            checkbox.checked = enabled;
            checkbox.onchange();
        } else if (key === 'debug') {
            debugMode = enabled;
            localStorage.setItem('chem2line_debug_mode', enabled ? '1' : '0');
        } else if (key === 'logs') {
            logPanel.hidden = !enabled;
            return { visible: enabled };
        }
    } else if (key !== 'status') {
        console.info('chem2line: pubchem, force-smiles, debug, logs (on|off), status');
    }
    return { debugMode, forceSMILES: forceSMILES.checked, pubchemOnline: online.checked };
};

const drawOptions = ['addAtomIndices', 'addBondIndices', 'explicitMethyl', 'addStereoAnnotation',
    'legend', 'bondLineWidth', 'legendFontSize'];

function drawingOptions() {
    const options = { width: canvasSize, height: canvasSize };
    for (const id of drawOptions) {
        const field = document.getElementById(id);
        if (field.type === 'checkbox') options[id] = field.checked;
        else if (id === 'legend') options.legend = field.value;
        else if (Number(field.value) > 0) options[id] = Number(field.value);
    }
    return options;
}

function setSVG(svg) {
    lastSVG = svg;
    drawing.innerHTML = svg;
}

async function highlight(smarts) {
    const source = currentSource;
    if (!source) return;
    const svg = smarts
        ? await Chem2Line.highlight(source, smarts, drawingOptions())
        : await Chem2Line.toSVG(source, drawingOptions());
    if (source === currentSource) {
        activeSmarts = smarts;
        setSVG(svg);
    }
}

async function redraw() {
    try {
        await highlight(activeSmarts);
    } catch (error) {
        status.textContent = '绘制失败：' + error.message;
    }
}

for (const id of drawOptions) document.getElementById(id).addEventListener('input', redraw);

function responsiveSize() {
    return Math.min(document.getElementById('right-panel').clientWidth - 20, 400);
}

function setSize(size) {
    canvasSize = size;
    sizeInput.value = size;
    viewer?.resizeViewer(size);
}

setSize(Number(localStorage.getItem('chem2line_canvas_size')) || responsiveSize());
window.addEventListener('resize', () => {
    if (window.innerWidth <= 768) viewer?.resizeViewer(responsiveSize());
});
document.getElementById('apply-size').onclick = () => {
    if (!sizeInput.reportValidity()) return;
    setSize(Number(sizeInput.value));
    localStorage.setItem('chem2line_canvas_size', sizeInput.value);
    redraw();
};

function resetFrontendState() {
    revision++;
    cancelQuery();
    tools.reset();
    auto3D.checked = true;
    currentSource = null;
    activeSmarts = '';
    for (const key of ['pubchem_online', 'debug_mode', 'force_smiles', 'canvas_size']) {
        localStorage.removeItem('chem2line_' + key);
    }
    online.checked = true;
    forceSMILES.checked = debugMode = false;
    logPanel.hidden = true;
    logPanel.textContent = '';
    input.value = '';
    currentCanonical = null;
    for (const id of ['can_smiles', 'descrs', 'standard_name', 'isomers']) {
        document.getElementById(id).replaceChildren();
    }
    setSVG('');
    setSize(responsiveSize());
    updateModel();
}

async function displayIsomers(isomers) {
    const container = document.getElementById('isomers');
    if (!container) return;
    container.innerHTML = '';
    const list = document.createElement('div');
    list.style.display = 'flex';
    list.style.flexWrap = 'wrap';
    list.style.gap = '8px';
    for (const it of isomers) {
        const box = document.createElement('div');
        box.style.border = '1px solid #ddd';
        box.style.padding = '6px';
        box.style.width = '140px';
        box.style.boxSizing = 'border-box';
        box.style.background = '#fafafa';

        const title = document.createElement('div');
        title.style.fontSize = '12px';
        title.style.wordBreak = 'break-all';
        title.innerText = 'CID:' + it.cid + '  ' + (it.smiles || '');
        box.appendChild(title);

        const thumbWrap = document.createElement('div');
        thumbWrap.style.width = '120px';
        thumbWrap.style.height = '120px';
        thumbWrap.style.overflow = 'hidden';
        thumbWrap.style.display = 'flex';
        thumbWrap.style.alignItems = 'center';
        thumbWrap.style.justifyContent = 'center';
        thumbWrap.style.marginTop = '6px';
        try {
            thumbWrap.innerHTML = await Chem2Line.toSVG(it.smiles, { width: 120, height: 120 });
        } catch (error) {
            thumbWrap.textContent = it.smiles;
        }
        box.appendChild(thumbWrap);

        const btn = document.createElement('button');
        btn.innerText = '加载';
        btn.style.marginTop = '6px';
        btn.onclick = () => loadMolecule(it.smiles, '已加载 CID:' + it.cid);
        box.appendChild(btn);

        list.appendChild(box);
    }
    container.appendChild(list);
}

function copySVG() {
    const svg = lastSVG;
    if (!svg) return alert('没有可复制的 SVG');

    // 渲染为 PNG，并只将 PNG 写入剪贴板以避免多 ClipboardItem 限制
    try {
        const svgBlob = new Blob([svg], { type: 'image/svg+xml;charset=utf-8' });
        const url = URL.createObjectURL(svgBlob);
        const img = new Image();
        img.onload = async function () {
            try {
                const canvas = document.createElement('canvas');
                canvas.width = img.naturalWidth || img.width || 800;
                canvas.height = img.naturalHeight || img.height || 600;
                const ctx = canvas.getContext('2d');
                ctx.clearRect(0, 0, canvas.width, canvas.height);
                ctx.drawImage(img, 0, 0);

                canvas.toBlob(async function (blob) {
                    try {
                        if (window.navigator.clipboard && window.ClipboardItem) {
                            // 仅写入 PNG
                            if (blob) {
                                const item = new ClipboardItem({ 'image/png': blob });
                                await navigator.clipboard.write([item]);
                                alert('图片已复制到剪贴板（PNG）');
                            } else {
                                alert('生成 PNG 失败');
                            }
                        } else {
                            const pngUrl = URL.createObjectURL(blob);
                            window.open(pngUrl, '_blank');
                            alert('浏览器不支持直接复制图片，已在新标签打开 PNG，右键复制或保存。');
                        }
                    } catch (e) {
                        alert('复制图片失败: ' + e);
                    } finally {
                        URL.revokeObjectURL(url);
                    }
                }, 'image/png');
            } catch (e) {
                URL.revokeObjectURL(url);
                alert('处理 SVG 失败: ' + e);
            }
        };
        img.onerror = function (e) {
            URL.revokeObjectURL(url);
            alert('SVG 转图片加载失败');
        };
        img.src = url;
    } catch (e) {
        alert('复制失败: ' + e);
    }
}

function copySVGSource() {
    const svg = lastSVG;
    if (!svg) return alert('没有可复制的 SVG');
    if (navigator.clipboard && navigator.clipboard.writeText) {
        navigator.clipboard.writeText(svg).then(() => alert('SVG 源已复制到剪贴板'), (e) => alert('复制失败: ' + e));
    } else {
        const ta = document.createElement('textarea');
        ta.value = svg;
        document.body.appendChild(ta);
        ta.select();
        try { document.execCommand('copy'); alert('SVG 源已复制到剪贴板'); } catch (e) { alert('复制失败'); }
        ta.remove();
    }
}

// 在新标签页打开当前 SVG（使用 blob URL）
function openSVGTab() {
    const svg = lastSVG;
    if (!svg) return alert('当前没有可打开的 SVG');
    try {
        let svgText = svg;
        if (!/^\s*<\?xml/i.test(svgText)) {
            svgText = '<?xml version="1.0" encoding="UTF-8"?>\n' + svgText;
        }
        const blob = new Blob([svgText], { type: 'image/svg+xml;charset=utf-8' });
        const url = URL.createObjectURL(blob);
        const w = window.open(url, '_blank');
        if (!w) {
            URL.revokeObjectURL(url);
            return alert('弹出窗口被阻止，请允许弹窗或手动复制 SVG');
        }
        // 延迟释放对象 URL，给新标签加载时间
        setTimeout(() => { try { URL.revokeObjectURL(url); } catch (e) {} }, 20000);
    } catch (e) {
        alert('打开 SVG 失败: ' + e);
    }
}

async function fetchStandardName() {
    cancelQuery();
    if (!online.checked) {
        status.textContent = '请先开启“联网访问 PubChem”模式';
        return;
    }
    const controller = pending = new AbortController();
    status.textContent = '查询中…';
    try {
        const smiles = currentCanonical || await Chem2Line.convert(input.value, 'smiles');
        let key;
        try {
            key = await Chem2Line.convert(smiles, 'inchikey');
        } catch (error) {
            debugLog('InChIKey 生成失败：' + error.message);
        }
        if (controller.signal.aborted) return;
        const name = await standardName(smiles, key, controller.signal);
        if (controller === pending) status.textContent = name;
    } catch (error) {
        if (!controller.signal.aborted) status.textContent = '查询异常：' + error.message;
    } finally {
        if (controller === pending) pending = null;
    }
}

function displayMolecule(source, result, message) {
    const { smiles, svg, descriptors, fingerprint } = result;
    currentSource = source;
    activeSmarts = '';
    currentCanonical = input.value = smiles;
    document.getElementById('can_smiles').textContent = smiles;
    const details = document.createElement('details');
    const summary = document.createElement('summary');
    summary.textContent = 'MFP2';
    details.append(summary, fingerprint);
    document.getElementById('descrs').replaceChildren('AMW: ' + descriptors.amw +
        ' · MolLogP: ' + descriptors.CrippenClogP, details);
    setSVG(svg);
    status.textContent = message;
    debugLog(message + '：' + smiles);
    tools.show(source, result);
    updateModel();
}

async function loadMolecule(text = input.value.trim(), message = '使用本地解析的 SMILES') {
    cancelQuery();
    if (!text) return alert('请输入 SMILES 或化学名称');
    const request = ++revision;
    document.getElementById('isomers').replaceChildren();
    status.textContent = '正在本地解析…';
    setHealthStatus('rdkit', 'yellow', 'RDKit 加载中');
    try {
        await Chem2Line.init();
        setHealthStatus('rdkit', 'green', 'RDKit 正常');
    } catch (error) {
        setHealthStatus('rdkit', 'red', 'RDKit 加载失败');
        if (revision === request) status.textContent = error.message;
        return;
    }
    if (revision !== request) return;
    let result;
    try {
        result = await Chem2Line.analyze(text, drawingOptions());
    } catch (error) {
        if (revision !== request) return;
        if (!(error instanceof SyntaxError) || text.includes('M  END')) {
            status.textContent = '绘制失败：' + error.message;
            return;
        }
    }
    if (revision !== request) return;
    if (result) {
        displayMolecule(text, result, message);
        return;
    }
    if (forceSMILES.checked || !online.checked) {
        status.textContent = forceSMILES.checked ? '强制SMILES模式：无法解析输入' : '本地解析失败，PubChem 联网模式已关闭';
        return;
    }

    const controller = pending = new AbortController();
    status.textContent = '正在查询 PubChem…';
    debugLog('查询 PubChem：' + text);
    try {
        const matches = await lookup(text, controller.signal);
        if (controller !== pending) return;
        if (matches.length === 1) {
            const result = await Chem2Line.analyze(matches[0].smiles, drawingOptions());
            if (pending === controller) displayMolecule(matches[0].smiles, result, '从 PubChem 获取到 SMILES');
        } else if (matches.length) {
            status.textContent = '请从 PubChem 结果中选择分子';
            await displayIsomers(matches);
        } else {
            status.textContent = 'PubChem 未返回 SMILES，请检查名称或分子式';
        }
    } catch (error) {
        if (!controller.signal.aborted) status.textContent = 'PubChem 查询失败：' + error.message;
    } finally {
        if (controller === pending) pending = null;
    }
}

input.oninput = () => {
    revision++;
    cancelQuery();
    status.textContent = '';
};
loadButton.onclick = () => loadMolecule();
document.getElementById('reset').onclick = resetFrontendState;
document.getElementById('copy-png').onclick = copySVG;
document.getElementById('copy-svg').onclick = copySVGSource;
document.getElementById('open-svg').onclick = openSVGTab;
document.getElementById('get-name-btn').onclick = fetchStandardName;
