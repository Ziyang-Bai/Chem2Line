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

function structureChoice(term, matches, choose) {
    const select = document.createElement('select');
    select.setAttribute('aria-label', term + ' 的匹配结构');
    select.add(new Option('请选择结构', ''));
    for (const { id, smiles } of matches) select.add(new Option(`${id}：${smiles}`, smiles));
    select.options[0].disabled = true;
    select.oninput = event => event.stopPropagation();
    select.onchange = () => choose(select.value);
    return select;
}

const previewSize = { width: 176, height: 120 };

function displayBatchRow(row, item, loadButton) {
    row.replaceChildren();
    const preview = row.insertCell();
    const molecule = row.insertCell();
    molecule.textContent = item.input;
    if (item.error) {
        preview.textContent = '无效';
        row.insertCell().textContent = item.error;
        return;
    }
    const image = new Image(88, 60);
    image.alt = item.smiles + ' 的结构式';
    image.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(item.svg);
    preview.append(image, loadButton(item.smiles, item.input));
    const formula = document.createElement('strong');
    formula.textContent = item.formula;
    molecule.prepend(formula, document.createElement('br'));
    if (item.smiles !== item.input) molecule.append(document.createElement('br'), '规范：' + item.smiles);
    const d = item.descriptors;
    row.insertCell().textContent = `AMW ${d.amw}\nLogP ${d.CrippenClogP}\nTPSA ${d.tpsa}`;
}

export function setupTools(root, { highlight, load, resolveInput }) {
    const get = id => root.querySelector('#' + id);
    const descriptors = get('descriptors');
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

    function enableMoleculeTools(enabled) {
        get('molecule-tools').hidden = !enabled;
        get('use-current').disabled = !enabled;
    }

    const pending = new Map();
    function clear(form) {
        pending.get(form)?.abort();
        pending.delete(form);
        form.querySelector('[role="status"]').textContent = '';
        form.querySelector('.tool-results')?.replaceChildren();
        if (form === batch) batchTable.hidden = true;
    }

    async function run(form, action) {
        const status = form.querySelector('[role="status"]');
        status.textContent = '处理中…';
        const controller = new AbortController();
        pending.set(form, controller);
        const current = () => pending.get(form) === controller;
        try {
            const message = await action(current, controller.signal);
            if (current()) status.textContent = message;
        } catch (error) {
            if (current()) status.textContent = error.message || String(error);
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
            run(form, submit);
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

    async function similarity(other) {
        const score = await Chem2Line.similarity(input, other);
        return 'Tanimoto 相似度：' + score.toFixed(4);
    }

    bind(compare, async (current, signal) => {
        const term = get('compare-input').value.trim();
        if (!term) throw new SyntaxError('请输入待比较的分子');
        try {
            return await similarity(term);
        } catch (error) {
            if (!(error instanceof SyntaxError) || !current()) throw error;
        }
        const matches = await resolveInput(term, signal);
        if (!current()) return;
        if (matches.length === 1) return similarity(matches[0].smiles);
        get('compare-choices').append(structureChoice(term, matches, smiles => {
            run(compare, () => similarity(smiles));
        }));
        return '找到多个匹配结果';
    });

    function loadButton(text, query) {
        const button = document.createElement('button');
        button.type = 'button';
        button.textContent = '加载';
        button.onclick = () => load(text, undefined, query);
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

    function displayBatch(rows) {
        const body = get('batch-rows');
        body.replaceChildren();
        let errors = 0, waiting = 0;
        const summary = () => `共 ${rows.length} 条，成功 ${rows.length - errors - waiting} 条，失败 ${errors} 条` +
            (waiting ? `，待选择 ${waiting} 条` : '');
        for (const item of rows) {
            const row = body.insertRow();
            if (!item.matches) {
                if (item.error) errors++;
                displayBatchRow(row, item, loadButton);
                continue;
            }
            waiting++;
            row.insertCell().textContent = item.input;
            const cell = row.insertCell();
            cell.colSpan = 2;
            const choice = structureChoice(item.input, item.matches, async smiles => {
                choice.disabled = true;
                try {
                    const [result] = await Chem2Line.batch([smiles], previewSize);
                    if (!row.isConnected) return;
                    result.input = item.input;
                    displayBatchRow(row, result, loadButton);
                    if (result.error) errors++;
                    waiting--;
                    batch.querySelector('[role="status"]').textContent = summary();
                } catch (error) {
                    if (!row.isConnected) return;
                    choice.disabled = false;
                    batch.querySelector('[role="status"]').textContent = error.message;
                }
            });
            cell.append(choice);
        }
        batchTable.hidden = false;
        return summary();
    }

    bind(batch, async (current, signal) => {
        const lines = get('batch-input').value.split('\n').map(line => line.trim()).filter(Boolean);
        if (!lines.length) throw new SyntaxError('请至少输入一个分子');
        const rows = await Chem2Line.batch(lines, previewSize);
        const lookups = new Map();
        const resolved = [];
        for (const [index, row] of rows.entries()) {
            if (!current()) return;
            if (!row.error || row.input.includes('M  END')) continue;
            if (!lookups.has(row.input)) lookups.set(row.input, resolveInput(row.input, signal));
            try {
                const matches = await lookups.get(row.input);
                if (matches.length === 1) resolved.push({ index, smiles: matches[0].smiles });
                else row.matches = matches;
            } catch (error) {
                if (signal.aborted) return;
                row.error = error.message;
            }
        }
        if (!current()) return;
        if (resolved.length) {
            const results = await Chem2Line.batch(resolved.map(item => item.smiles), previewSize);
            results.forEach((result, i) => {
                const { index } = resolved[i];
                result.input = lines[index];
                rows[index] = result;
            });
        }
        if (current()) return displayBatch(rows);
    });

    function show(text, result) {
        input = text;
        groups = result.groups;
        highlighted = false;
        // 从批量结果加载分子时保留列表，方便继续选择。
        for (const form of pending.keys()) clear(form);
        clear(search);
        clear(compare);
        smarts.value = '';
        enableMoleculeTools(true);
        const { atoms, bonds } = result.stereo;
        const lines = [
            '分子式：' + result.formula,
            '手性中心：' + (atoms.map(a => `${a.atom} (${a.label})`).join('、') || '无'),
            '双键构型：' + (bonds.map(b => `${b.atoms.join('–')} (${b.label})`).join('、') || '无')
        ];
        for (const [key, value] of Object.entries(result.descriptors)) {
            lines.push(`${descriptorNames[key] || key}：${value}`);
        }
        descriptors.innerText = lines.join('\n');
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
        for (const tool of root.querySelectorAll('details[open]')) tool.open = false;
        descriptors.replaceChildren();
        get('groups').replaceChildren();
        enableMoleculeTools(false);
    }

    function cancelLookups() {
        for (const form of [compare, batch]) {
            if (pending.has(form)) clear(form);
        }
    }

    reset();
    return { show, reset, cancelLookups };
}
