(() => {
    'use strict';

    const script = globalThis.document?.currentScript;
    // 跨域经典脚本的 import() 默认基址可能是 about:blank。
    function loadModule(path) {
        return import(script?.src ? new URL(path, script.src) : path);
    }

    let ready;
    function init(options) {
        if (!ready) {
            const start = globalThis.initRDKitModule
                ? globalThis.initRDKitModule(options)
                : loadModule('./runtime.mjs').then(runtime => runtime.load(options));
            ready = start.catch(error => {
                ready = null;
                throw error;
            });
        }
        return ready;
    }

    function withMol(rdkit, input, callback) {
        // MolBlock 第一行是标题，允许留空。
        const source = input.includes('M  END') ? input : input.trim();
        const mol = source && rdkit.get_mol(source);
        if (!mol) throw new SyntaxError('无法解析分子：' + input);
        try {
            return callback(mol);
        } finally {
            mol.delete();
        }
    }

    function draw(mol, options) {
        const svg = mol.get_svg_with_highlights(JSON.stringify(options)).replace(/^<\?xml[^>]*>\s*/, '');
        if (!svg.startsWith('<svg')) throw new Error('生成 SVG 失败');
        return svg;
    }

    async function toSVG(input, options = {}) {
        return withMol(await init(), input, mol => draw(mol, options));
    }

    async function analyzeMol(input, callback) {
        const [rdkit, analysis] = await Promise.all([init(), loadModule('./analysis.mjs')]);
        return withMol(rdkit, input, mol => callback(analysis, rdkit, mol));
    }

    function analyze(input, options = {}) {
        return analyzeMol(input, (analysis, rdkit, mol) => ({
            smiles: mol.get_smiles(), svg: draw(mol, options), ...analysis.analyze(rdkit, mol)
        }));
    }

    function functionalGroups(input) {
        return analyzeMol(input, (analysis, rdkit, mol) => analysis.functionalGroups(rdkit, mol));
    }

    function search(input, smarts) {
        return analyzeMol(input, (analysis, rdkit, mol) => analysis.search(rdkit, mol, smarts));
    }

    function highlight(input, smarts, options = {}) {
        return analyzeMol(input, (analysis, rdkit, mol) => {
            const matches = analysis.search(rdkit, mol, smarts);
            const atoms = new Set();
            const bonds = new Set();
            for (const match of matches) {
                for (const i of match.atoms) atoms.add(i);
                for (const i of match.bonds) bonds.add(i);
            }
            return draw(mol, { ...options, atoms: [...atoms], bonds: [...bonds] });
        });
    }

    function similarity(input, other) {
        return analyzeMol(input, (analysis, rdkit, mol) =>
            withMol(rdkit, other, second => analysis.similarity(mol, second)));
    }

    function convert(input, format) {
        return analyzeMol(input, (analysis, rdkit, mol) => analysis.convert(rdkit, mol, format));
    }

    function toMolBlock(input) {
        return convert(input, 'molblock');
    }

    async function to3D(smiles) {
        const compute = await loadModule('./compute.mjs');
        return compute.to3D(smiles);
    }

    async function batch(inputs, options = {}) {
        if (!inputs.length) return [];
        if (typeof document !== 'undefined') {
            const compute = await loadModule('./compute.mjs');
            return compute.batch(inputs, options);
        }
        const [rdkit, analysis] = await Promise.all([init(), loadModule('./analysis.mjs')]);
        return inputs.map(input => {
            try {
                return withMol(rdkit, input, mol => ({
                    input, smiles: mol.get_smiles(), svg: draw(mol, options), ...analysis.properties(mol)
                }));
            } catch (error) {
                return { input, error: error.message || String(error) };
            }
        });
    }

    const skip = 'script, style, textarea, input, select, pre, code, kbd, samp, noscript, template, svg, math, [contenteditable]';

    function renderText(rdkit, current, left, right, options) {
        const text = current.data;
        let start = text.indexOf(left);
        const fragment = document.createDocumentFragment();
        let offset = 0;
        let count = 0;
        while (start >= 0) {
            const from = start + left.length;
            const end = text.indexOf(right, from);
            if (end < 0) break;
            const smiles = text.slice(from, end).trim();
            try {
                const svg = withMol(rdkit, smiles, mol => draw(mol, options));
                const image = new DOMParser().parseFromString(svg, 'image/svg+xml').documentElement;
                image.setAttribute('role', 'img');
                image.setAttribute('aria-label', smiles);
                fragment.append(text.slice(offset, start), image);
                offset = end + right.length;
                count++;
            } catch (error) {
                if (!(error instanceof SyntaxError)) throw error;
            }
            start = text.indexOf(left, end + right.length);
        }
        if (offset) {
            fragment.append(text.slice(offset));
            current.replaceWith(fragment);
        }
        return count;
    }

    async function renderInElement(root = document.body, { left = '{{smiles:', right = '}}', ...options } = {}) {
        if (typeof left !== 'string' || typeof right !== 'string' || !left || !right) {
            throw new TypeError('SMILES 分隔符必须是非空字符串');
        }
        const walker = document.createTreeWalker(root, NodeFilter.SHOW_TEXT);
        let node = root.nodeType === Node.TEXT_NODE ? root : walker.nextNode();
        let count = 0;
        let rdkit;
        while (node) {
            const current = node;
            node = walker.nextNode();
            const index = current.data.indexOf(left);
            if (index < 0 || !current.data.includes(right, index + left.length) || current.parentElement?.closest(skip)) continue;
            if (!rdkit) rdkit = await init();
            if (current.parentNode && root.contains(current)) count += renderText(rdkit, current, left, right, options);
        }
        return count;
    }

    function observe(root = document.body, options = {}) {
        const render = node => renderInElement(node, options).catch(console.error);
        const observer = new MutationObserver(records => {
            const changed = new Set();
            for (const record of records) {
                if (record.type === 'characterData') changed.add(record.target);
                for (const node of record.addedNodes) changed.add(node);
            }
            for (const node of changed) {
                if (root.contains(node) && !changed.has(node.parentNode) && !node.matches?.(skip)) render(node);
            }
        });
        observer.observe(root, { childList: true, characterData: true, subtree: true });
        render(root);
        return observer;
    }

    const api = { init, toSVG, analyze, functionalGroups, search, highlight, similarity, convert, toMolBlock, to3D, batch, renderInElement, observe };
    if (typeof module !== 'undefined' && module.exports) module.exports = api;
    else globalThis.Chem2Line = api;

    if (script?.hasAttribute('data-auto-render')) {
        const { left, right } = script.dataset;
        const render = () => observe(document.body, { left, right });
        if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', render, { once: true });
        else render();
    }
})();
