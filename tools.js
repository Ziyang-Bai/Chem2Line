const descriptorNames = {
    exactmw: '精确质量', amw: '平均分子量', CrippenClogP: '脂水分配系数 LogP',
    CrippenMR: '摩尔折射率', tpsa: '拓扑极性表面积 (Å²)', labuteASA: '可及表面积 (Å²)',
    NumHBA: '氢键受体数', NumHBD: '氢键供体数', lipinskiHBA: 'Lipinski 受体数',
    lipinskiHBD: 'Lipinski 供体数', NumRotatableBonds: '可旋转键数', NumAmideBonds: '酰胺键数',
    NumAtoms: '原子数', NumHeavyAtoms: '重原子数', NumHeteroatoms: '杂原子数',
    FractionCSP3: 'sp³ 碳占比', NumRings: '环数', NumAromaticRings: '芳香环数',
    NumAliphaticRings: '脂肪环数', NumSaturatedRings: '饱和环数', NumHeterocycles: '杂环数',
    NumAromaticHeterocycles: '芳香杂环数', NumSaturatedHeterocycles: '饱和杂环数',
    NumAliphaticHeterocycles: '脂肪杂环数', NumSpiroAtoms: '螺原子数', NumBridgeheadAtoms: '桥头原子数',
    NumAtomStereoCenters: '原子立体中心数', NumUnspecifiedAtomStereoCenters: '未指定构型的中心数'
};

function displayDescriptors(body, descriptors) {
    body.replaceChildren();
    for (const [key, value] of Object.entries(descriptors)) {
        const row = body.insertRow();
        const label = document.createElement('th');
        label.scope = 'row';
        label.textContent = descriptorNames[key] || key;
        if (descriptorNames[key]) {
            const code = document.createElement('code');
            code.textContent = key;
            label.append(' ', code);
        }
        row.append(label);
        row.insertCell().textContent = value;
    }
}

function displayBatch(body, rows, loadButton) {
    body.replaceChildren();
    let errors = 0;
    for (const item of rows) {
        const row = body.insertRow();
        const preview = row.insertCell();
        const molecule = row.insertCell();
        molecule.textContent = item.input;
        if (item.error) {
            errors++;
            preview.textContent = '无效';
            const error = row.insertCell();
            error.className = 'tool-error';
            error.textContent = item.error;
            continue;
        }
        const image = new Image(88, 60);
        image.alt = item.smiles + ' 的结构式';
        image.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(item.svg);
        preview.append(image, loadButton(item.input));
        const formula = document.createElement('strong');
        formula.textContent = item.formula;
        molecule.prepend(formula, document.createElement('br'));
        if (item.smiles !== item.input) molecule.append(document.createElement('br'), '规范：' + item.smiles);
        const d = item.descriptors;
        row.insertCell().textContent = `AMW ${d.amw}\nLogP ${d.CrippenClogP}\nTPSA ${d.tpsa}`;
    }
    return `共 ${rows.length} 条，成功 ${rows.length - errors} 条，失败 ${errors} 条`;
}

export function setupTools(root, { highlight, load }) {
    root.lang = 'zh-CN';
    root.setAttribute('aria-labelledby', 'tools-title');
    root.innerHTML = `
        <div class="tool-heading">
            <h2 id="tools-title">分子工具</h2>
            <strong id="formula"></strong><code id="tools-smiles"></code>
        </div>
        <div role="tablist" aria-labelledby="tools-title">
            <button role="tab" id="properties-tab" aria-controls="properties">性质</button>
            <button role="tab" id="substructure-tab" aria-controls="substructure">子结构</button>
            <button role="tab" id="similarity-tab" aria-controls="similarity">相似度</button>
            <button role="tab" id="convert-tab" aria-controls="convert">转换</button>
            <button role="tab" id="batch-tab" aria-controls="batch">批量</button>
        </div>
        <div role="tabpanel" id="properties" aria-labelledby="properties-tab" tabindex="0">
            <p id="tools-empty">请先加载分子，或直接使用格式转换和批量分析。</p>
            <div id="molecule-properties" hidden>
                <div id="stereo-atoms"></div>
                <div id="stereo-bonds"></div>
                <small>原子和键的索引均从 0 开始。</small>
                <div class="tool-table" tabindex="0" role="region" aria-label="分子描述符">
                    <table>
                        <thead><tr><th>RDKit 描述符</th><th>数值</th></tr></thead>
                        <tbody id="descriptors"></tbody>
                    </table>
                </div>
            </div>
        </div>
        <form role="tabpanel" id="substructure" aria-labelledby="substructure-tab">
            <div class="tool-row">
                <strong>官能团</strong><small>点击查看匹配并高亮</small>
                <button type="button" id="clear-highlight">清除高亮</button>
            </div>
            <div id="groups"></div>
            <label for="smarts">SMARTS 子结构查询</label>
            <div class="tool-row">
                <input id="smarts" placeholder="例如 [CX3]=[OX1]" required>
                <button type="submit">查询并高亮</button>
            </div>
            <div role="status"></div>
            <ol id="matches" class="tool-results"></ol>
        </form>
        <form role="tabpanel" id="similarity" aria-labelledby="similarity-tab">
            <label for="compare-input">与当前分子比较（SMILES）</label>
            <div class="tool-row">
                <input id="compare-input" placeholder="例如 CC(=O)O" required>
                <button type="submit">计算相似度</button>
            </div>
            <div role="status"></div>
        </form>
        <form role="tabpanel" id="convert" aria-labelledby="convert-tab">
            <div class="tool-row">
                <label for="convert-input">SMILES 或 MolBlock</label>
                <button type="button" id="use-current">使用当前分子</button>
            </div>
            <textarea id="convert-input" rows="3" wrap="off" placeholder="粘贴 MolBlock 时请保留空白标题行" required></textarea>
            <div class="tool-row">
                <label for="convert-format">输出格式</label>
                <select id="convert-format">
                    <option value="smiles">SMILES</option>
                    <option value="molblock">MolBlock</option>
                    <option value="inchi">InChI</option>
                    <option value="inchikey">InChIKey</option>
                </select>
                <button type="submit">转换</button>
            </div>
            <div role="status"></div>
            <div class="tool-results" id="convert-result"></div>
        </form>
        <form role="tabpanel" id="batch" aria-labelledby="batch-tab">
            <label for="batch-input">批量分析 · 每行一个 SMILES</label>
            <textarea id="batch-input" rows="3" placeholder="CCO&#10;c1ccccc1" required></textarea>
            <button type="submit">批量分析</button>
            <div role="status"></div>
            <div class="tool-table" tabindex="0" role="region" aria-label="批量分析结果" hidden>
                <table>
                    <thead><tr><th>结构式</th><th>分子式 / SMILES</th><th>性质</th></tr></thead>
                    <tbody class="tool-results" id="batch-rows"></tbody>
                </table>
            </div>
        </form>`;

    const get = id => root.querySelector('#' + id);
    const tabs = root.querySelectorAll('[role="tab"]');
    const search = get('substructure');
    const compare = get('similarity');
    const convert = get('convert');
    const batch = get('batch');
    const batchTable = batch.querySelector('.tool-table');
    const smarts = get('smarts');
    const source = get('convert-input');
    let input;
    let groups;
    let highlighted = false;

    for (const field of root.querySelectorAll('input, textarea')) {
        field.spellcheck = false;
        field.autocapitalize = 'off';
        field.autocomplete = 'off';
    }

    function selectTab(selected) {
        for (const tab of tabs) {
            const active = tab === selected;
            tab.setAttribute('aria-selected', active);
            tab.tabIndex = active ? 0 : -1;
            get(tab.getAttribute('aria-controls')).hidden = !active;
        }
    }

    for (const tab of tabs) {
        tab.onclick = () => selectTab(tab);
        tab.onkeydown = event => {
            const enabled = [...tabs].filter(item => !item.disabled);
            const index = enabled.indexOf(tab);
            let next;
            if (event.key === 'ArrowRight') next = enabled[(index + 1) % enabled.length];
            else if (event.key === 'ArrowLeft') next = enabled[(index + enabled.length - 1) % enabled.length];
            else if (event.key === 'Home') next = enabled[0];
            else if (event.key === 'End') next = enabled[enabled.length - 1];
            else return;
            event.preventDefault();
            selectTab(next);
            next.focus();
        };
    }

    const pending = new Map();
    function clear(form) {
        pending.delete(form);
        form.querySelector('[role="status"]').textContent = '';
        form.querySelector('.tool-results')?.replaceChildren();
        if (form === batch) batchTable.hidden = true;
    }

    async function run(form, action) {
        const status = form.querySelector('[role="status"]');
        status.classList.remove('tool-error');
        status.textContent = '处理中…';
        pending.set(form, action);
        const current = () => pending.get(form) === action;
        try {
            const message = await action(current);
            if (current()) status.textContent = message;
        } catch (error) {
            if (current()) {
                status.classList.add('tool-error');
                status.textContent = error.message || String(error);
            }
        } finally {
            if (current()) pending.delete(form);
        }
    }

    function bind(form, submit) {
        form.oninput = () => {
            if (form === search && highlighted) clearHighlight();
            else clear(form);
        };
        form.onsubmit = event => {
            event.preventDefault();
            clear(form);
            run(form, current => submit(current));
        };
    }

    bind(search, async current => {
        const query = smarts.value.trim();
        const known = groups.find(group => group.smarts === query);
        const matches = known ? known.matches : await Chem2Line.search(input, query);
        if (!current()) return;
        highlighted = matches.length > 0;
        await highlight(highlighted ? query : '');
        if (!current()) return;
        const list = get('matches');
        for (const { atoms, bonds } of matches) {
            const item = document.createElement('li');
            item.textContent = `原子：${atoms.join(', ')} · 键：${bonds.join(', ') || '无'}`;
            list.append(item);
        }
        return `匹配 ${matches.length} 处（索引从 0 开始）`;
    });

    function clearHighlight() {
        highlighted = false;
        clear(search);
        run(search, async () => {
            await highlight('');
            return '已清除高亮';
        });
    }

    get('clear-highlight').onclick = clearHighlight;

    bind(compare, async () => {
        const score = await Chem2Line.similarity(input, get('compare-input').value.trim());
        return 'Tanimoto 相似度：' + score.toFixed(4);
    });

    function loadButton(text) {
        const button = document.createElement('button');
        button.type = 'button';
        button.textContent = '加载';
        button.onclick = () => run(button.form, async () => {
            await load(text);
            return '已加载分子';
        });
        return button;
    }

    get('use-current').onclick = () => {
        clear(convert);
        source.value = input;
        source.focus();
    };

    bind(convert, async current => {
        const text = source.value;
        const format = get('convert-format').value;
        const result = await Chem2Line.convert(text, format);
        if (!current()) return;
        const output = document.createElement('textarea');
        output.id = 'convert-output';
        output.readOnly = true;
        output.spellcheck = false;
        output.setAttribute('aria-label', '转换结果');
        output.rows = format === 'molblock' ? 6 : 2;
        if (format === 'molblock') output.wrap = 'off';
        output.value = result;
        get('convert-result').append(output, loadButton(text));
        return '转换结果';
    });

    bind(batch, async current => {
        const lines = get('batch-input').value.split('\n').map(line => line.trim()).filter(Boolean);
        if (!lines.length) throw new SyntaxError('请至少输入一个 SMILES');
        const rows = await Chem2Line.batch(lines, { width: 176, height: 120 });
        if (!current()) return;
        const message = displayBatch(get('batch-rows'), rows, loadButton);
        batchTable.hidden = false;
        return message;
    });

    function show(text, result) {
        input = text;
        groups = result.groups;
        highlighted = false;
        // 从批量结果加载分子时保留列表，方便继续选择。
        for (const form of pending.keys()) form.querySelector('[role="status"]').textContent = '';
        pending.clear();
        clear(search);
        clear(compare);
        smarts.value = '';
        get('tools-empty').hidden = true;
        get('molecule-properties').hidden = false;
        get('substructure-tab').disabled = get('similarity-tab').disabled = get('use-current').disabled = false;
        get('formula').textContent = result.formula;
        get('tools-smiles').textContent = result.smiles;
        const { atoms, bonds } = result.stereo;
        get('stereo-atoms').textContent = '手性中心：' + (atoms.map(a => `${a.atom} (${a.label})`).join('、') || '无');
        get('stereo-bonds').textContent = '双键构型：' + (bonds.map(b => `${b.atoms.join('–')} (${b.label})`).join('、') || '无');
        displayDescriptors(get('descriptors'), result.descriptors);
        const list = get('groups');
        list.replaceChildren();
        if (!groups.length) list.textContent = '未匹配到常见官能团';
        for (const group of groups) {
            const button = document.createElement('button');
            button.type = 'button';
            button.textContent = `${group.name} × ${group.matches.length}`;
            button.title = group.smarts;
            button.onclick = () => {
                smarts.value = group.smarts;
                search.requestSubmit();
            };
            list.append(button);
        }
    }

    function reset() {
        input = groups = null;
        highlighted = false;
        for (const form of root.querySelectorAll('form')) {
            form.reset();
            clear(form);
        }
        for (const id of ['formula', 'tools-smiles', 'stereo-atoms', 'stereo-bonds', 'descriptors', 'groups']) {
            get(id).replaceChildren();
        }
        get('tools-empty').hidden = false;
        get('molecule-properties').hidden = true;
        get('substructure-tab').disabled = get('similarity-tab').disabled = get('use-current').disabled = true;
        selectTab(tabs[0]);
    }

    reset();
    return { show, reset };
}
