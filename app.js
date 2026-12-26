import { setupTools } from './tools.js';
import { setupHistory } from './history.js';
import { setupOffline, namesCached } from './offline.js';
import { lookup, standardName } from './pubchem.js';

const input = document.getElementById('smiles_input');
const status = document.getElementById('standard_name');
const drawing = document.getElementById('drawing');
const sizeInput = document.getElementById('canvasSizeInput');
const online = document.getElementById('pubchemOnline');
const forceSMILES = document.getElementById('forceSMILES');
const logPanel = document.getElementById('log-panel');
let debugMode = localStorage.getItem('chem2line_debug_mode') === '1';
const auto3D = document.getElementById('auto-3d');
const tools = setupTools(document.getElementById('tools'), { highlight, load: loadMolecule, resolveInput });
const record = setupHistory(document.getElementById('history'), loadMolecule);
const downloads = document.querySelectorAll('#downloads button');
let viewer;
let currentCanonical;
let currentSource;
let activeSmarts = '';
let revision = 0;
let canvasSize;
let lastSVG;
let pending;

const rdkitStatus = document.getElementById('rdkit-health-text');

async function updateModel() {
    const smiles = currentCanonical;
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
    if (!online.checked) {
        cancelQuery();
        tools.cancelLookups();
    }
    localStorage.setItem('chem2line_pubchem_online', online.checked ? '1' : '0');
};
forceSMILES.onchange = () => {
    if (forceSMILES.checked) {
        cancelQuery();
        tools.cancelLookups();
    }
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
    for (const button of downloads) button.disabled = !svg;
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

const defaultSize = 400;

function setSize(size) {
    canvasSize = size;
    sizeInput.value = size;
    viewer?.resizeViewer(size);
}

setSize(Number(localStorage.getItem('chem2line_canvas_size')) || defaultSize);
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
    setSize(defaultSize);
    updateModel();
}

async function displayIsomers(isomers, query, signal) {
    const container = document.getElementById('isomers');
    const list = document.createDocumentFragment();
    for (const it of isomers) {
        const box = document.createElement('div');
        const title = document.createElement('div');
        title.innerText = it.id + '  ' + it.smiles;
        box.appendChild(title);

        const thumbWrap = document.createElement('div');
        try {
            thumbWrap.innerHTML = await Chem2Line.toSVG(it.smiles, { width: 120, height: 120 });
        } catch (error) {
            thumbWrap.textContent = it.smiles;
        }
        box.appendChild(thumbWrap);

        if (signal.aborted) return;
        const btn = document.createElement('button');
        btn.innerText = '加载';
        btn.onclick = () => loadMolecule(it.smiles, '已加载 ' + it.id, query);
        box.appendChild(btn);

        list.appendChild(box);
    }
    container.replaceChildren(list);
}

function svgBlob() {
    return new Blob([lastSVG], { type: 'image/svg+xml;charset=utf-8' });
}

async function pngBlob() {
    const url = URL.createObjectURL(svgBlob());
    try {
        const image = new Image();
        image.src = url;
        await image.decode();
        const canvas = document.createElement('canvas');
        canvas.width = image.naturalWidth;
        canvas.height = image.naturalHeight;
        canvas.getContext('2d').drawImage(image, 0, 0);
        const blob = await new Promise(resolve => canvas.toBlob(resolve, 'image/png'));
        if (!blob) throw new Error('生成 PNG 失败');
        return blob;
    } finally {
        URL.revokeObjectURL(url);
    }
}

function download(blob, format) {
    const link = document.createElement('a');
    link.href = URL.createObjectURL(blob);
    link.download = 'Chem2Line.' + format;
    link.click();
    setTimeout(() => URL.revokeObjectURL(link.href), 1000);
}

async function exportFile(format) {
    try {
        if (format === 'svg') return download(svgBlob(), format);
        if (format === 'png') return download(await pngBlob(), format);
        const mol = await Chem2Line.toMolBlock(currentSource);
        const block = mol.endsWith('\n') ? mol : mol + '\n';
        const blob = format === 'sdf'
            ? new Blob([block, '$$$$\n'], { type: 'chemical/x-mdl-sdfile' })
            : new Blob([block], { type: 'chemical/x-mdl-molfile' });
        download(blob, format);
    } catch (error) {
        status.textContent = '下载失败：' + error.message;
    }
}

for (const button of downloads) button.onclick = () => exportFile(button.value);

async function copyPNG() {
    if (!lastSVG) return alert('没有可复制的图片');
    try {
        if (!navigator.clipboard || !window.ClipboardItem) {
            await exportFile('png');
            return;
        }
        await navigator.clipboard.write([new ClipboardItem({ 'image/png': pngBlob() })]);
        alert('图片已复制到剪贴板');
    } catch (error) {
        alert('复制图片失败：' + error.message);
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

function displayMolecule(source, result, message, query) {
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
    record(query, smiles);
    updateModel();
}

const namesURL = new URL('./names-zh.json?v=1', import.meta.url);
const namesMirror = namesURL.hostname === 'chem2line.pages.dev' ? 'c2l.efish.top' : 'chem2line.pages.dev';
const nameQueries = new WeakMap();
let nameDatabase;

setupOffline(namesURL, () => nameDatabase ??= loadNames());

async function readNames(response) {
    const data = await response.json();
    if (data?.names && data.structures) {
        let found = false;
        for (const name in data.names) {
            const ids = data.names[name];
            if (!Array.isArray(ids) || !ids.length || !ids.every(id => Array.isArray(data.structures[id]))) {
                throw new Error('名称库索引错误');
            }
            found = true;
        }
        if (found) return data;
    }
    throw new Error('名称库格式错误');
}

async function loadNames() {
    let cache;
    try {
        cache = await globalThis.caches?.open('chem2line-names');
        const saved = await cache?.match(namesURL);
        if (saved) {
            const data = await readNames(saved);
            namesCached();
            return data;
        }
    } catch (error) {
        debugLog('读取名称库缓存失败：' + error.message);
    }

    const mirror = new URL('/names-zh.json' + namesURL.search, 'https://' + namesMirror);
    for (const url of [namesURL, mirror]) {
        for (let attempt = 0; attempt < 2; attempt++) {
            try {
                const response = await fetch(url, { signal: AbortSignal.timeout(12000), cache: 'no-store' });
                if (!response.ok) {
                    debugLog(`${url.hostname} 名称库：HTTP ${response.status}`);
                    if (response.status < 500 && response.status !== 408) break;
                } else {
                    const copy = cache && response.clone();
                    const data = await readNames(response);
                    if (cache) {
                        await cache.put(namesURL, copy).then(namesCached)
                            .catch(error => debugLog('保存名称库失败：' + error.message));
                    }
                    return data;
                }
            } catch (error) {
                debugLog(`${url.hostname} 名称库：${error.message}`);
            }
            if (!attempt) await new Promise(resolve => setTimeout(resolve, 500));
        }
    }
    nameDatabase = null;
    return null;
}

async function resolveInput(text, signal) {
    if (forceSMILES.checked) throw new Error('强制 SMILES 模式：无法解析输入');
    // 共享下载，失败时同一批次只尝试一次，下次提交可重新加载。
    if (!nameQueries.has(signal)) {
        nameDatabase ??= loadNames();
        nameQueries.set(signal, nameDatabase);
    }
    const database = await nameQueries.get(signal);
    signal.throwIfAborted();
    if (!database && !online.checked) throw new Error('中文名称库加载失败，PubChem 联网模式已关闭');
    const name = text.normalize('NFC')
        .replace(/[！-～]/g, c => String.fromCharCode(c.charCodeAt(0) - 0xfee0))
        .replace(/[‐‑‒–—―−]/g, '-').replace(/\s+/g, ' ').trim();
    if (database && Object.hasOwn(database.names, name)) {
        const local = [];
        for (const id of database.names[name]) {
            for (const smiles of database.structures[id]) {
                if (!local.some(item => item.smiles === smiles)) local.push({ id, smiles });
            }
        }
        if (local.length) return local;
        if (!online.checked) throw new Error('名称库已收录该名称，暂无可用结构');
    }
    if (!online.checked) throw new Error('本地未找到匹配结构，PubChem 联网模式已关闭');
    debugLog('查询 PubChem：' + name);
    const matches = await lookup(name, signal);
    if (!matches.length) throw new Error('PubChem 未找到匹配的结构');
    return matches;
}

async function loadMolecule(text = input.value.trim(), message = '使用本地解析的 SMILES', query = text) {
    cancelQuery();
    if (!text) return alert('请输入名称、分子式或 SMILES');
    const request = ++revision;
    document.getElementById('isomers').replaceChildren();
    status.textContent = '正在本地解析…';
    rdkitStatus.textContent = 'RDKit 加载中';
    try {
        await Chem2Line.init();
        rdkitStatus.textContent = 'RDKit 正常';
    } catch (error) {
        rdkitStatus.textContent = 'RDKit 加载失败';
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
        displayMolecule(text, result, message, query);
        return;
    }
    const controller = pending = new AbortController();
    status.textContent = '正在查找分子…';
    try {
        const matches = await resolveInput(text, controller.signal);
        if (controller !== pending) return;
        if (matches.length === 1) {
            const result = await Chem2Line.analyze(matches[0].smiles, drawingOptions());
            if (pending === controller) displayMolecule(matches[0].smiles, result, '已加载 ' + matches[0].id, query);
        } else {
            status.textContent = '请选择匹配的分子';
            await displayIsomers(matches, query, controller.signal);
        }
    } catch (error) {
        if (!controller.signal.aborted) status.textContent = error.message;
    } finally {
        if (controller === pending) pending = null;
    }
}

input.oninput = () => {
    revision++;
    cancelQuery();
    status.textContent = '';
};
document.getElementById('molecule-input').onsubmit = event => {
    event.preventDefault();
    loadMolecule(input.value.trim(), undefined, input.value);
};
document.getElementById('reset').onclick = resetFrontendState;
document.getElementById('copy-png').onclick = copyPNG;
document.getElementById('copy-svg').onclick = copySVGSource;
document.getElementById('open-svg').onclick = openSVGTab;
document.getElementById('get-name-btn').onclick = fetchStandardName;
